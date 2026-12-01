"""Contract for the actuated five-point sail family.

This module is deliberately separate from ``support_contract``: the legacy
fixed-anchor family keeps its no-amplitude, one-step, no-transform guards.  The
actuated family starts from a frozen fixed-anchor parent, adds a local slider
axis at selected cable ends, and appends explicit ACT stages.

The contract freezes:
* the source deck digest and the base step;
* one start/end node pair per actuated cable end;
* the local slider axis derived from the start->end direction;
* absolute prescribed totals per stage (never increments);
* the ACT-P -> ACT-N -> ACT-H/ACT-D -> ACT-C branch graph;
* the unapproved mechanical-screening template and submission budget.

Nothing here submits a job or opens an ODB.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

import run_fixed_anchor_problem as rfp
import support_contract as sc
from vendor import srp_load_kernel as kernel

SUPPORT_MODEL = 'actuated_fivepoint_sail_v1'
SCHEMA = 'cable-actuation-contract/v1'
SCHEMA_V2 = 'cable-actuation-contract/v2'
LOAD_MODEL_FIXED_TRACTION = 'fixed_direction_current_area_v1'
STAGE_SCHEMA = 'cable-actuation-stage-validation/v1'
PREPARE_SCHEMA = 'cable-actuation-prepare/v1'
STAGE_IDS = ('ACT-P', 'ACT-N', 'ACT-H', 'ACT-D', 'ACT-C')
STAGE_PARENTS = {'ACT-P': None, 'ACT-N': 'ACT-P', 'ACT-H': 'ACT-N',
                 'ACT-D': 'ACT-N', 'ACT-C': 'ACT-D'}
STAGE_KINDS = {'ACT-P': 'preload', 'ACT-N': 'srp', 'ACT-H': 'hold',
               'ACT-D': 'defect', 'ACT-C': 'recovery'}
STAGE_LOADS = {'ACT-P': 'none', 'ACT-N': 'srp', 'ACT-H': 'srp',
               'ACT-D': 'srp', 'ACT-C': 'srp'}
STAGE_KINDS_V2 = {'ACT-P': 'preload', 'ACT-N': 'traction', 'ACT-H': 'hold',
                  'ACT-D': 'defect', 'ACT-C': 'recovery'}
STAGE_LOADS_V2 = {'ACT-P': 'none', 'ACT-N': 'fixed_direction_current_area',
                  'ACT-H': 'fixed_direction_current_area',
                  'ACT-D': 'fixed_direction_current_area',
                  'ACT-C': 'fixed_direction_current_area'}
END_ROLES = ('defect', 'recovery')


class ActuationContractError(ValueError):
    pass


def sha256_file(path: Path) -> str:
    return sc.sha256_file(Path(path))


def load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write_json(path: Path, payload) -> None:
    sc.write_json(path, payload)


def _fail(message: str) -> None:
    raise ActuationContractError(message)


def _require(mapping: dict, key: str, where: str):
    if key not in mapping:
        _fail('%s lacks %r' % (where, key))
    return mapping[key]


def _finite(value, where: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        _fail('%s is not numeric: %r' % (where, value))
    if not math.isfinite(number):
        _fail('%s is not finite: %r' % (where, value))
    return number


def _unit(vector: Sequence[float], where: str) -> np.ndarray:
    array = np.asarray(vector, dtype=float)
    if array.shape != (3,):
        _fail('%s must have three components' % where)
    norm = float(np.linalg.norm(array))
    if not norm > 0.0:
        _fail('%s has zero length' % where)
    return array / norm


def local_axes(axis: Sequence[float], reference: Sequence[float] = (0.0, 0.0, 1.0)) -> dict:
    """Return a right-handed local frame with local X along ``axis``."""
    x = _unit(axis, 'actuation axis')
    ref = np.asarray(reference, dtype=float)
    if ref.shape != (3,) or not float(np.linalg.norm(ref)) > 0.0:
        ref = np.array([0.0, 0.0, 1.0])
    ref = ref / float(np.linalg.norm(ref))
    if float(np.linalg.norm(np.cross(ref, x))) < 1e-9:
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(x[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
    y = np.cross(ref, x)
    y = y / float(np.linalg.norm(y))
    z = np.cross(x, y)
    frame = np.vstack([x, y, z])
    if not np.allclose(frame @ frame.T, np.eye(3), atol=1e-12):
        _fail('local actuation frame is not orthonormal')
    if not np.isclose(float(np.linalg.det(frame)), 1.0, atol=1e-12):
        _fail('local actuation frame is not right-handed')
    return {'x': [float(v) for v in x], 'y': [float(v) for v in y],
            'z': [float(v) for v in z],
            'data': [float(v) for v in x] + [float(v) for v in y]}


def _single_set_node(deck: sc.Deck, name: str, where: str) -> Tuple[str, int, Tuple[float, float, float]]:
    if not isinstance(name, str) or not name:
        _fail('%s set name is empty' % where)
    nodes = deck.resolve_nset(name)
    if len(nodes) != 1:
        _fail('%s %r must resolve to exactly one node, got %d' % (where, name, len(nodes)))
    instance, label = nodes[0]
    return instance, int(label), deck.instance_point(instance, int(label))


def _ledger_map(deck: sc.Deck,
                through_step: Optional[str] = None) -> Dict[Tuple[str, int, int], dict]:
    return {(entry['instance'], int(entry['label']), int(entry['dof'])): entry
            for entry in sc.effective_boundary_ledger(deck, through_step)}


def _validate_boundary_lineage(deck: sc.Deck, source: sc.Deck, contract: dict,
                               stage_id: str) -> Tuple[dict, set]:
    source_ledger = _ledger_map(source)
    allowed_new = {(end['instance'], end['node_label'], dof)
                   for end in contract['ends'] for dof in range(1, 7)}
    terminal_totals = None
    terminal_changed = None
    for chain_stage in stage_chain(contract, stage_id):
        chain_id = chain_stage['id']
        totals = effective_totals(contract, chain_id)
        ledger = _ledger_map(deck, chain_stage['step_name'])
        for end in contract['ends']:
            key = (end['instance'], end['node_label'], 1)
            entry = ledger.get(key)
            if entry is None:
                _fail('stage %s lacks boundary value for %s/%d/1'
                      % (chain_id, end['instance'], end['node_label']))
            if not math.isclose(float(entry['value']), totals[end['id']], abs_tol=1e-12):
                _fail('stage %s total for %s is %r, expected %r'
                      % (chain_id, end['id'], entry['value'], totals[end['id']]))
            for dof in range(2, 7):
                other = ledger.get((end['instance'], end['node_label'], dof))
                if other is None or abs(float(other['value'])) > 1e-15:
                    _fail('stage %s end %s DOF %d is not fixed at zero'
                          % (chain_id, end['id'], dof))
        changed = set(changed_ends(contract, chain_id))
        inherited_nonzero = {(end['instance'], end['node_label'], 1)
                             for end in contract['ends']
                             if not math.isclose(totals[end['id']], 0.0, abs_tol=1e-15)}
        for key, entry in source_ledger.items():
            actual = ledger.get(key)
            if actual is None:
                _fail('stage %s lost base boundary %r' % (chain_id, key))
            if key in inherited_nonzero:
                continue
            if not math.isclose(float(actual['value']), float(entry['value']),
                                abs_tol=1e-15):
                _fail('stage %s changed non-actuated boundary %r' % (chain_id, key))
        for key in ledger:
            if key not in source_ledger and key not in allowed_new:
                _fail('stage %s introduced an unexpected boundary key %r'
                      % (chain_id, key))
        step_records = [record for record in deck.boundaries
                        if record.scope == chain_stage['step_name']]
        for end in contract['ends']:
            has_record = any(any(row.target == end['end_set'] and row.dof1 <= 1 <= row.dof2
                                 for row in record.rows) for record in step_records)
            if end['id'] in changed and not has_record:
                _fail('stage %s lacks a step boundary row for %s'
                      % (chain_id, end['id']))
            if end['id'] not in changed and has_record:
                _fail('stage %s changed inherited end %s' % (chain_id, end['id']))
        terminal_totals = totals
        terminal_changed = changed
    return terminal_totals, terminal_changed


def _stress_values_match(left: Sequence[float], right: Sequence[float]) -> bool:
    return (len(left) == len(right)
            and all(math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-12)
                    for a, b in zip(left, right)))


def _validate_initial_stress(deck: sc.Deck, contract: dict, stage_id: str) -> int:
    rows = initial_stress_rows(deck)
    removed_elements = set()
    for row in contract['initial_stress']['removed_rows']:
        removed_elements.update(deck.resolve_elset(row['target']))
    retained = []
    for row in contract['initial_stress']['retained_rows']:
        elements = frozenset(deck.resolve_elset(row['target']))
        if not elements:
            _fail('retained initial-stress target %r resolves to no elements'
                  % row['target'])
        retained.append((elements, tuple(float(v) for v in row['values'])))
    assignments = []
    seen_elements = set()
    for row in rows:
        elements = frozenset(deck.resolve_elset(row['target']))
        if not elements:
            _fail('initial-stress target %r resolves to no elements' % row['target'])
        if seen_elements & elements:
            _fail('stage %s has duplicate initial-stress assignment for an element'
                  % stage_id)
        seen_elements.update(elements)
        if elements & removed_elements:
            _fail('stage %s re-added initial stress on a removed actuated element'
                  % stage_id)
        assignments.append((elements, tuple(float(v) for v in row['values'])))
    for elements, values in assignments:
        if not any(elements == expected_elements
                   and _stress_values_match(values, expected_values)
                   for expected_elements, expected_values in retained):
            _fail('stage %s has an unexpected initial-stress assignment' % stage_id)
    for expected_elements, expected_values in retained:
        if not any(elements == expected_elements
                   and _stress_values_match(values, expected_values)
                   for elements, values in assignments):
            _fail('stage %s lost a retained initial-stress assignment' % stage_id)
    return len(assignments)


def _provenance(text: str) -> dict:
    values = {}
    for line in text.splitlines()[:30]:
        if not line.startswith('**'):
            continue
        body = line[2:].strip()
        if ':' in body:
            key, value = body.split(':', 1)
            values[key.strip().lower().replace(' ', '_')] = value.strip()
    return values


def initial_stress_rows(deck: sc.Deck) -> List[dict]:
    """Freeze *Initial Conditions, type=STRESS rows with line numbers."""
    rows: List[dict] = []
    for block in deck.blocks:
        if block.name != 'initial conditions':
            continue
        if str(block.params.get('type', '')).upper() != 'STRESS':
            continue
        for line_no, text in block.data():
            tokens = [token.strip() for token in text.split(',')]
            if not tokens or not tokens[0]:
                _fail('malformed initial-stress row at line %d' % line_no)
            target = tokens[0]
            values = [_finite(token, 'initial-stress value at line %d' % line_no)
                      for token in tokens[1:] if token]
            elements = deck.resolve_elset(target)
            rows.append({'target': target,
                         'values': values,
                         'instances': sorted({instance for instance, _ in elements}),
                         'element_count': len(elements),
                         'line': line_no,
                         'keyword_line': block.keyword_line,
                         'text': text})
    return rows


def _check_base_deck(deck: sc.Deck, case: dict, base_step: str) -> dict:
    if len(deck.steps) != 1 or deck.steps[0] != base_step:
        _fail('source deck must contain exactly one step named %r, got %r'
              % (base_step, deck.steps))
    if any(block.name == 'cload' for block in deck.blocks):
        _fail('source deck already contains *Cload')
    if any(block.name in ('dsload', 'dload') for block in deck.blocks):
        _fail('source deck already contains a distributed load')
    if deck.amplitudes:
        _fail('source deck contains *Amplitude; the actuated family declares its own history')
    if deck.transforms:
        _fail('source deck contains *Transform; actuation axes must be created by this family')
    if deck.restart_read:
        _fail('source deck contains *Restart, read')
    if deck.spring_blocks:
        _fail('source deck contains *Spring/*Dashpot; refusing to inherit numerical grounding')
    if deck.unexpected_constraints:
        _fail('source deck contains unexpected constraints: %r'
              % [(b.name, b.keyword_line) for b in deck.unexpected_constraints])
    if any(record.op == 'new' for record in deck.boundaries):
        _fail('source deck contains *Boundary, OP=NEW')
    if any(record.amplitude for record in deck.boundaries):
        _fail('source deck contains an amplitude on *Boundary')
    membrane = _require(case, 'membrane_instance', 'case')
    if membrane not in deck.instances:
        _fail('membrane instance %r is not in the source deck' % membrane)
    return {'steps': list(deck.steps), 'membrane': membrane}


def _validate_screening(screening: dict) -> dict:
    if not isinstance(screening, dict):
        _fail('screening must be an object')
    required = ('force_residual', 'moment_residual', 'anchor_displacement',
                'cable_axial', 'energy_ratio', 'edge_displacement', 'vf')
    missing = [key for key in required if key not in screening]
    if missing:
        _fail('screening lacks keys: %s' % missing)
    approved = screening.get('approved')
    if not isinstance(approved, bool):
        _fail('screening.approved must be a boolean')
    for key in ('force_residual', 'moment_residual', 'anchor_displacement',
                'cable_axial', 'energy_ratio'):
        if not isinstance(screening[key], dict):
            _fail('screening.%s must be an object' % key)
    if approved:
        try:
            rfp.validate_mechanical_preflight(screening)
        except rfp.PreflightError as exc:
            _fail('approved screening lacks numeric gates: %s' % exc)
    return json.loads(json.dumps(screening))


def _validate_traction(case: dict, deck: sc.Deck, membrane_instance: str,
                       membrane_part: str) -> dict:
    traction = _require(case, 'traction', 'case')
    if case.get('load_model') != LOAD_MODEL_FIXED_TRACTION:
        _fail('v2 load_model must be %s' % LOAD_MODEL_FIXED_TRACTION)
    if not isinstance(traction, dict):
        _fail('traction must be an object')
    required = ('magnitude_Pa', 'direction_global', 'distribution', 'area_basis',
                'follower', 'constant_resultant', 'coordinate_system',
                'surface_name', 'surface_side', 'reference_point_global')
    missing = [key for key in required if key not in traction]
    if missing:
        _fail('traction lacks keys: %s' % missing)
    magnitude = _finite(traction['magnitude_Pa'], 'traction.magnitude_Pa')
    if magnitude <= 0.0:
        _fail('traction.magnitude_Pa must be positive')
    direction = np.asarray(traction['direction_global'], dtype=float)
    if direction.shape != (3,) or not np.all(np.isfinite(direction)):
        _fail('traction.direction_global must have three finite components')
    if not math.isclose(float(np.linalg.norm(direction)), 1.0,
                        rel_tol=0.0, abs_tol=1e-12):
        _fail('traction.direction_global must be a unit vector; no silent normalization')
    origin = np.asarray(traction['reference_point_global'], dtype=float)
    if origin.shape != (3,) or not np.all(np.isfinite(origin)):
        _fail('traction.reference_point_global must have three finite components')
    quadrature = traction.get('quadrature', {})
    if not isinstance(quadrature, dict):
        _fail('traction.quadrature must be an object')
    relative_tolerance = _finite(
        quadrature.get('relative_tolerance', 1e-4),
        'traction.quadrature.relative_tolerance')
    if relative_tolerance <= 0.0:
        _fail('traction.quadrature.relative_tolerance must be positive')
    moment_scale = quadrature.get('moment_scale', 'force_times_length')
    if moment_scale != 'force_times_length':
        _fail('traction.quadrature.moment_scale must be force_times_length')
    if traction['distribution'] != 'uniform':
        _fail('traction.distribution must be uniform')
    if traction['area_basis'] != 'current':
        _fail('traction.area_basis must be current')
    if traction['follower'] is not False:
        _fail('traction.follower must be false')
    if traction['constant_resultant'] is not False:
        _fail('traction.constant_resultant must be false')
    if traction['coordinate_system'] != 'global':
        _fail('traction.coordinate_system must be global')
    side = str(traction['surface_side']).upper()
    if side not in ('SPOS', 'SNEG'):
        _fail('traction.surface_side must be SPOS or SNEG')
    surface_name = traction['surface_name']
    elset_name = traction.get('surface_elset_name', 'SAIL_LOAD_ELSET')
    if not isinstance(surface_name, str) or not surface_name:
        _fail('traction.surface_name is empty')
    if not isinstance(elset_name, str) or not elset_name:
        _fail('traction.surface_elset_name is empty')
    if surface_name in deck.surfaces:
        _fail('traction surface name %r already exists in the source deck' % surface_name)
    if elset_name in deck.assembly_elsets:
        _fail('traction elset name %r already exists in the assembly' % elset_name)
    for part in deck.parts.values():
        if elset_name in part.get('elsets', {}):
            _fail('traction elset name %r already exists in a part' % elset_name)
    part = deck.parts[membrane_part]
    labels = []
    types = set()
    for label, etype, _ in part['elements']:
        if etype not in ('S8R5', 'STRI65'):
            _fail('membrane element %d has unsupported type %r' % (label, etype))
        labels.append(int(label))
        types.add(etype)
    if not labels:
        _fail('membrane part has no shell elements for the traction surface')
    if len(labels) != len(set(labels)):
        _fail('duplicate membrane element labels')
    surface = {
        'name': surface_name,
        'type': 'ELEMENT',
        'elset_name': elset_name,
        'side': side,
        'instance': membrane_instance,
        'element_labels': sorted(labels),
        'element_count': len(labels),
        'element_types': sorted(types),
    }
    surface['digest'] = sc.canonical_sha256(surface)
    return {
        'load_model': LOAD_MODEL_FIXED_TRACTION,
        'magnitude_Pa': magnitude,
        'direction_global': [float(v) for v in direction],
        'reference_point_global': [float(v) for v in origin],
        'distribution': 'uniform',
        'area_basis': 'current',
        'follower': False,
        'constant_resultant': False,
        'coordinate_system': 'global',
        'quadrature': {'relative_tolerance': relative_tolerance,
                       'moment_scale': moment_scale},
        'surface': surface,
    }


def _validate_convergence(value: dict) -> dict:
    if not isinstance(value, dict):
        _fail('convergence must be an object')
    required = ('r_load_max', 'shape_relative_max', 'shape_resolution_m',
                'consecutive', 'max_trials')
    missing = [key for key in required if key not in value]
    if missing:
        _fail('convergence lacks keys: %s' % missing)
    result = {}
    for key in ('r_load_max', 'shape_relative_max', 'shape_resolution_m'):
        result[key] = _finite(value[key], 'convergence.%s' % key)
        if result[key] <= 0.0:
            _fail('convergence.%s must be positive' % key)
    for key in ('consecutive', 'max_trials'):
        item = value[key]
        if not isinstance(item, int) or isinstance(item, bool) or item < 1:
            _fail('convergence.%s must be a positive integer' % key)
        result[key] = item
    return result


def _validate_budget(budget: dict) -> dict:
    if not isinstance(budget, dict):
        _fail('submission_budget must be an object')
    required = ('act_p', 'act_n', 'act_h', 'act_d', 'act_c', 'total',
                'native_submission_approved')
    missing = [key for key in required if key not in budget]
    if missing:
        _fail('submission_budget lacks keys: %s' % missing)
    for key in ('act_p', 'act_n', 'act_h', 'act_d', 'act_c', 'total'):
        value = budget[key]
        if not isinstance(value, int) or isinstance(value, bool) or value < 0:
            _fail('submission_budget.%s must be a non-negative integer' % key)
    expected = sum(budget[key] for key in ('act_p', 'act_n', 'act_h', 'act_d', 'act_c'))
    if budget['total'] != expected:
        _fail('submission_budget.total %d != stage sum %d'
              % (budget['total'], expected))
    if budget['native_submission_approved'] is not False:
        _fail('preparation contract must keep native_submission_approved=false')
    return json.loads(json.dumps(budget))


def _normalise_total(value, end_id: str, stage_id: str) -> dict:
    if not isinstance(value, dict):
        _fail('%s/%s boundary total must be an object' % (stage_id, end_id))
    extra = set(value) - {'total_m'}
    if extra:
        _fail('%s/%s has unsupported keys %s; only absolute total_m is allowed'
              % (stage_id, end_id, sorted(extra)))
    if 'total_m' not in value:
        _fail('%s/%s lacks total_m' % (stage_id, end_id))
    return {'total_m': _finite(value['total_m'], '%s/%s total_m' % (stage_id, end_id))}


def _validate_stage(stage: dict, index: int, end_by_id: dict,
                    mode: str = 'v1') -> dict:
    if not isinstance(stage, dict):
        _fail('stage %d must be an object' % index)
    stage_id = _require(stage, 'id', 'stage %d' % index)
    if stage_id not in STAGE_IDS:
        _fail('unknown stage id %r' % stage_id)
    kinds = STAGE_KINDS_V2 if mode == 'v2' else STAGE_KINDS
    loads = STAGE_LOADS_V2 if mode == 'v2' else STAGE_LOADS
    if stage.get('kind') != kinds[stage_id]:
        _fail('%s kind must be %r' % (stage_id, kinds[stage_id]))
    if stage.get('parent') != STAGE_PARENTS[stage_id]:
        _fail('%s parent must be %r' % (stage_id, STAGE_PARENTS[stage_id]))
    if stage.get('load_policy') != loads[stage_id]:
        _fail('%s load_policy must be %r' % (stage_id, loads[stage_id]))
    step_name = _require(stage, 'step_name', stage_id)
    if step_name != 'Step-%s' % stage_id:
        _fail('%s step_name must be %r' % (stage_id, 'Step-%s' % stage_id))
    if stage.get('amplitude') not in (None,):
        _fail('%s declares amplitude %r; amplitude ramps are not implemented in this '
              'preparation (step-linear only)' % (stage_id, stage.get('amplitude')))
    period = _finite(_require(stage, 'period', stage_id), '%s period' % stage_id)
    initial = _finite(_require(stage, 'initial_increment', stage_id),
                      '%s initial_increment' % stage_id)
    minimum = _finite(_require(stage, 'min_increment', stage_id),
                      '%s min_increment' % stage_id)
    maximum = _finite(_require(stage, 'max_increment', stage_id),
                      '%s max_increment' % stage_id)
    if period <= 0.0 or initial <= 0.0 or minimum <= 0.0 or maximum <= 0.0:
        _fail('%s increments and period must be positive' % stage_id)
    if minimum > maximum:
        _fail('%s min_increment > max_increment' % stage_id)
    if initial > period:
        _fail('%s initial_increment exceeds period' % stage_id)

    totals = _require(stage, 'boundary_totals', stage_id)
    changes: List[str] = []
    if totals == 'inherit':
        normalised = 'inherit'
    else:
        if not isinstance(totals, dict):
            _fail('%s boundary_totals must be "inherit" or an object' % stage_id)
        normalised = {}
        for end_id, value in totals.items():
            if end_id not in end_by_id:
                _fail('%s boundary total names unknown end %r' % (stage_id, end_id))
            normalised[end_id] = _normalise_total(value, end_id, stage_id)
            changes.append(end_id)
    if stage_id == 'ACT-P':
        if normalised == 'inherit' or set(normalised) != set(end_by_id):
            _fail('ACT-P must prescribe an absolute total for every actuated end')
    elif stage_id in ('ACT-N', 'ACT-H'):
        if normalised != 'inherit':
            _fail('%s must not change prescribed end totals' % stage_id)
    elif stage_id == 'ACT-D':
        if normalised == 'inherit' or len(normalised) != 1:
            _fail('ACT-D must change exactly one defect end total')
        end_id = next(iter(normalised))
        if end_by_id[end_id]['role'] != 'defect':
            _fail('ACT-D may only change a defect-role end, got %r' % end_id)
    elif stage_id == 'ACT-C':
        if normalised == 'inherit' or not normalised:
            _fail('ACT-C must change at least one recovery end total')
        for end_id in normalised:
            if end_by_id[end_id]['role'] != 'recovery':
                _fail('ACT-C may only change recovery-role ends, got %r' % end_id)
    return {'id': stage_id, 'kind': kinds[stage_id],
            'parent': STAGE_PARENTS[stage_id], 'step_name': step_name,
            'load_policy': loads[stage_id],
            'period': period, 'initial_increment': initial,
            'min_increment': minimum, 'max_increment': maximum,
            'boundary_totals': normalised, 'changes': sorted(changes),
            'amplitude': None}


def _validate_stage_graph(stages: List[dict], mode: str = 'v1') -> List[dict]:
    by_id = {stage['id']: stage for stage in stages}
    if len(by_id) != len(stages):
        _fail('duplicate stage id')
    for required in ('ACT-P', 'ACT-N', 'ACT-H', 'ACT-D'):
        if required not in by_id:
            _fail('contract lacks required stage %s' % required)
    if 'ACT-C' in by_id:
        pass
    for stage in stages:
        parent = stage['parent']
        if parent is not None and parent not in by_id:
            _fail('%s parent %r is missing' % (stage['id'], parent))
    # Walk each root-to-leaf path and reject cycles/unknown lineage.
    for stage in stages:
        seen = set()
        current = stage
        while current is not None:
            if current['id'] in seen:
                _fail('stage graph contains a cycle at %s' % current['id'])
            seen.add(current['id'])
            current = by_id.get(current['parent']) if current['parent'] else None
    ordered = [by_id[key] for key in STAGE_IDS if key in by_id]
    if [stage['id'] for stage in ordered] != [stage['id'] for stage in stages]:
        _fail('stages must be ordered %s' % [key for key in STAGE_IDS if key in by_id])
    return ordered


def stage_chain(contract: dict, stage_id: str) -> List[dict]:
    by_id = {stage['id']: stage for stage in contract['stages']}
    if stage_id not in by_id:
        _fail('unknown stage %r' % stage_id)
    chain = []
    current = by_id[stage_id]
    while current is not None:
        chain.append(current)
        current = by_id.get(current['parent']) if current['parent'] else None
    return list(reversed(chain))


def effective_totals(contract: dict, stage_id: str) -> Dict[str, float]:
    totals = {end['id']: 0.0 for end in contract['ends']}
    for stage in stage_chain(contract, stage_id):
        if stage['boundary_totals'] == 'inherit':
            continue
        for end_id, value in stage['boundary_totals'].items():
            totals[end_id] = float(value['total_m'])
    return totals


def changed_ends(contract: dict, stage_id: str) -> List[str]:
    for stage in contract['stages']:
        if stage['id'] == stage_id:
            return list(stage['changes'])
    _fail('unknown stage %r' % stage_id)


def extraction_contract(contract: dict) -> dict:
    """Return the support-contract view consumed by the ODB extractor.

    ``removal.nodes`` is used here as the membrane edge diagnostic set, not as
    a boundary-condition removal instruction.
    """
    return {
        'support_model': sc.SUPPORT_MODEL,
        'membrane': contract['membrane'],
        'removal': {'nodes': list(contract['edge_nodes'])},
        'outer_anchors': contract['anchors'],
        'constraints': contract['constraints'],
    }


def _source_contract_check(base_contract: Optional[dict], base_contract_path: Optional[Path],
                           provenance: dict, ends: List[dict],
                           membrane_instance: str) -> Optional[dict]:
    if base_contract is None and base_contract_path is None:
        return None
    if base_contract is None:
        base_contract = load_json(Path(base_contract_path))
    if base_contract.get('support_model') != sc.SUPPORT_MODEL:
        _fail('base contract is not for %s' % sc.SUPPORT_MODEL)
    if base_contract.get('source', {}).get('sha256') != provenance.get('source_sha256'):
        _fail('source provenance digest differs from the base contract')
    if base_contract.get('membrane', {}).get('instance') != membrane_instance:
        _fail('base contract membrane instance differs')
    anchors = base_contract.get('outer_anchors', {})
    for end in ends:
        if end['end_set'] not in anchors:
            _fail('end set %r is not an outer anchor in the base contract' % end['end_set'])
        expected = [tuple(item) for item in anchors[end['end_set']]['nodes']]
        if expected != [(end['instance'], end['node_label'])]:
            _fail('end set %r membership differs from the base contract' % end['end_set'])
    payload = {'path': str(base_contract_path) if base_contract_path else None,
               'sha256': (sha256_file(Path(base_contract_path))
                          if base_contract_path else sc.canonical_sha256(base_contract)),
               'support_model': base_contract['support_model']}
    return payload


def build_contract(source: Path, case: dict, base_contract: Optional[dict] = None,
                   base_contract_path: Optional[Path] = None) -> dict:
    source = Path(source)
    if not source.exists():
        _fail('source deck does not exist: %s' % source)
    if case.get('support_model') != SUPPORT_MODEL:
        _fail('case support_model must be %s' % SUPPORT_MODEL)
    case_schema = case.get('schema')
    if case_schema == SCHEMA_V2:
        schema = SCHEMA_V2
        mode = 'v2'
    elif case_schema in (None, SCHEMA, 'cable-actuation-case/v1'):
        schema = SCHEMA
        mode = 'v1'
    else:
        _fail('unsupported contract schema %r' % case_schema)
    if mode == 'v1' and case.get('load_model') is not None:
        _fail('v1 contract must not declare load_model')
    if mode == 'v2':
        for key in ('ray', 'convergence', 'optics'):
            if key in case:
                _fail('v2 fixed-traction contract must not declare %r' % key)
        _require(case, 'load_model', 'case')
    deck = sc.parse_deck(source)
    base_step = _require(case, 'base_step', 'case')
    base = _check_base_deck(deck, case, base_step)
    membrane_instance = base['membrane']
    membrane_part = deck.instances[membrane_instance]['part']
    provenance = _provenance(deck.text)
    source_digest = sha256_file(source)
    ray = None
    convergence = None
    traction = None
    if mode == 'v1':
        ray_raw = _require(case, 'ray', 'case')
        if not isinstance(ray_raw, (list, tuple)) or len(ray_raw) != 3:
            _fail('case ray must have three components')
        ray = [_finite(value, 'case ray') for value in ray_raw]
        ray_norm = math.sqrt(sum(value * value for value in ray))
        if not math.isclose(ray_norm, 1.0, abs_tol=1e-12):
            _fail('case ray must be a unit vector')
    else:
        traction = _validate_traction(case, deck, membrane_instance, membrane_part)
    geometry_info = None
    if case.get('base_geometry'):
        geometry_path = Path(case['base_geometry'])
        if not geometry_path.exists():
            _fail('base_geometry does not exist: %s' % geometry_path)
        if mode == 'v2':
            from vendor import srp_load_kernel as geometry_loader
            nodes, _, _ = geometry_loader.load_case(geometry_path)
            mismatches = sc.reference_coordinate_mismatches(
                deck, membrane_instance, nodes)
            if mismatches:
                _fail('base_geometry coordinates differ from the source reference: %s'
                      % mismatches[:5])
        geometry_info = {'path': str(geometry_path),
                         'sha256': sha256_file(geometry_path),
                         'bytes': geometry_path.stat().st_size}

    ends = []
    seen_ids = set()
    seen_sets = set()
    actuated_instances = set()
    for index, raw in enumerate(_require(case, 'ends', 'case')):
        if not isinstance(raw, dict):
            _fail('ends[%d] must be an object' % index)
        end_id = _require(raw, 'id', 'ends[%d]' % index)
        if not isinstance(end_id, str) or not end_id:
            _fail('ends[%d].id must be a non-empty string' % index)
        if end_id in seen_ids:
            _fail('duplicate end id %r' % end_id)
        role = raw.get('role')
        if role not in END_ROLES:
            _fail('end %r role must be one of %s' % (end_id, END_ROLES))
        end_set = _require(raw, 'end_set', 'end %r' % end_id)
        start_set = _require(raw, 'start_set', 'end %r' % end_id)
        if end_set in seen_sets:
            _fail('duplicate end set %r' % end_set)
        seen_sets.add(end_set)
        end_instance, end_label, end_xyz = _single_set_node(deck, end_set, 'end')
        start_instance, start_label, start_xyz = _single_set_node(deck, start_set, 'start')
        if end_instance != start_instance:
            _fail('end %r start/end instances differ: %s vs %s'
                  % (end_id, start_instance, end_instance))
        if end_label == start_label:
            _fail('end %r start and end labels are identical' % end_id)
        if end_instance == membrane_instance:
            _fail('end %r is a membrane node; actuation must target a cable end' % end_id)
        end_xyz_np = np.asarray(end_xyz, dtype=float)
        start_xyz_np = np.asarray(start_xyz, dtype=float)
        axis = end_xyz_np - start_xyz_np
        frame = local_axes(axis, raw.get('transform_reference', (0.0, 0.0, 1.0)))
        ledger = _ledger_map(deck)
        for dof in range(1, 7):
            entry = ledger.get((end_instance, end_label, dof))
            if entry is None:
                _fail('end %r/%s.%d is not fixed in the source deck'
                      % (end_id, end_instance, end_label))
            if abs(float(entry['value'])) > 1e-15:
                _fail('end %r/%s.%d has non-zero base value %r'
                      % (end_id, end_instance, end_label, entry['value']))
        ends.append({
            'id': end_id,
            'role': role,
            'end_set': end_set,
            'start_set': start_set,
            'instance': end_instance,
            'node_label': end_label,
            'start_label': start_label,
            'end_xyz_m': [float(v) for v in end_xyz_np],
            'start_xyz_m': [float(v) for v in start_xyz_np],
            'axis_end_minus_start': [float(v) for v in (axis / float(np.linalg.norm(axis)))],
            'local_frame': frame,
            'base_dofs_fixed_zero': list(range(1, 7)),
        })
        seen_ids.add(end_id)
        actuated_instances.add(end_instance)
    if not any(end['role'] == 'defect' for end in ends):
        _fail('at least one defect-role end is required')
    if not any(end['role'] == 'recovery' for end in ends):
        _fail('at least one recovery-role end is required')
    end_by_id = {end['id']: end for end in ends}

    ledger = _ledger_map(deck)
    anchors = {}
    for record in deck.boundaries:
        for row in record.rows:
            target = row.target
            set_name = target.split('.', 1)[1] if '.' in target else target
            if not (set_name.startswith('CABLE_') and set_name.endswith('_ENDSET')):
                continue
            nodes = deck.resolve_nset(target)
            if not nodes:
                _fail('anchor set %r resolves to no nodes' % target)
            detail = anchors.setdefault(target, {
                'instance': sorted({instance for instance, _ in nodes}),
                'nodes': [[instance, int(label)] for instance, label in sorted(nodes)],
                'rows': [],
                'actuated': target in seen_sets,
            })
            detail['rows'].append({'scope': record.scope, 'dof1': row.dof1,
                                   'dof2': row.dof2, 'value': row.value,
                                   'line': row.line_no})
    if not anchors:
        _fail('no CABLE_*_ENDSET anchors found')
    for target, detail in anchors.items():
        covered = set()
        for row in detail['rows']:
            covered.update(range(row['dof1'], row['dof2'] + 1))
        if not {1, 2, 3, 4, 5, 6} <= covered:
            _fail('anchor %r is not fixed in U1-U6' % target)
        for instance, label in detail['nodes']:
            for dof in range(1, 7):
                entry = ledger.get((instance, int(label), dof))
                if entry is None or abs(float(entry['value'])) > 1e-15:
                    _fail('anchor %s/%d DOF %d is not fixed at zero'
                          % (instance, label, dof))
        detail['end_id'] = next((end['id'] for end in ends
                                 if end['end_set'] == target), None)
    edge_nodes = sorted(sc.membrane_boundary_nodes(deck.parts[membrane_part]))
    coupling_refs = {}
    for coupling in deck.couplings:
        nodes = deck.resolve_nset(coupling['ref_node'])
        coupling_refs[coupling['name']] = {
            'ref_node': coupling['ref_node'],
            'nodes': [[instance, int(label)] for instance, label in sorted(nodes)],
            'distributing': coupling['distributing'],
        }

    stages = _validate_stage_graph(
        [_validate_stage(raw, index, end_by_id, mode) for index, raw in
         enumerate(_require(case, 'stages', 'case'))], mode)

    initial_policy = _require(case, 'initial_stress', 'case')
    policy = initial_policy.get('policy') if isinstance(initial_policy, dict) else None
    if policy not in ('remove_cable_initial_stress', 'retain_documented'):
        _fail('initial_stress.policy must be remove_cable_initial_stress or retain_documented')
    rationale = initial_policy.get('rationale', '')
    stress_rows = initial_stress_rows(deck)
    if policy == 'remove_cable_initial_stress':
        removed = [row for row in stress_rows
                   if set(row['instances']) and set(row['instances']) <= actuated_instances]
        retained = [row for row in stress_rows if row not in removed]
    else:
        if not isinstance(rationale, str) or not rationale.strip():
            _fail('retain_documented requires a non-empty rationale')
        removed = []
        retained = stress_rows
    if any(set(row['instances']) & actuated_instances and row not in removed
           for row in stress_rows) and policy == 'remove_cable_initial_stress':
        _fail('could not cleanly separate an actuated cable initial-stress row')

    screening = _validate_screening(_require(case, 'screening', 'case'))
    budget = _validate_budget(_require(case, 'submission_budget', 'case'))
    if mode == 'v1':
        convergence = _validate_convergence(case.get('convergence', {
            'r_load_max': 1e-6, 'shape_relative_max': 1e-3,
            'shape_resolution_m': 1e-12, 'consecutive': 2, 'max_trials': 6,
        }))
    base_contract_info = _source_contract_check(
        base_contract, base_contract_path, provenance, ends, membrane_instance)

    payload = {
        'schema': schema,
        'support_model': SUPPORT_MODEL,
        'case': _require(case, 'case', 'case'),
        'source': {'path': str(source), 'sha256': source_digest,
                   'bytes': source.stat().st_size,
                   'provenance': provenance},
        'base_contract': base_contract_info,
        'membrane': {'part': membrane_part, 'instance': membrane_instance,
                     'nodes': len(deck.parts[membrane_part]['nodes']),
                     'elements': len(deck.parts[membrane_part]['elements'])},
        'base_step': {'name': base_step,
                      'static': next((deck.lines[b.keyword_line - 1]
                                      for b in deck.blocks if b.name == 'static'), None)},
        'base_geometry': geometry_info,
        'anchors': anchors,
        'edge_nodes': edge_nodes,
        'ends': ends,
        'stages': stages,
        'initial_stress': {
            'policy': policy,
            'rationale': rationale,
            'remove_instances': sorted(actuated_instances),
            'removed_rows': [{'target': row['target'], 'values': row['values'],
                              'instances': row['instances'], 'line': row['line'],
                              'keyword_line': row['keyword_line'],
                              'text': row['text']} for row in removed],
            'retained_rows': [{'target': row['target'], 'values': row['values'],
                               'instances': row['instances'], 'line': row['line'],
                               'keyword_line': row['keyword_line'],
                               'text': row['text']} for row in retained],
        },
        'constraints': {
            'couplings': deck.couplings,
            'coupling_refs': coupling_refs,
            'ties': deck.ties,
            'surfaces': deck.surfaces,
        },
        'screening': screening,
        'submission_budget': budget,
        'native_submission_approved': False,
        'guards': {
            'one_base_step': True,
            'no_source_cload': True,
            'no_source_amplitude': True,
            'no_source_transform': True,
            'no_source_restart': True,
            'no_source_spring': True,
            'no_boundary_op_new': True,
            'actuated_ends_fixed_zero': True,
            'stages_ordered': True,
            'absolute_totals_only': True,
            'screening_unapproved': not screening['approved'],
            'native_submission_unapproved': True,
        },
    }
    if mode == 'v1':
        payload['ray'] = ray
        payload['optics'] = {'P_N_per_m2': kernel.P_SRP,
                             'absorptivity': kernel.ABSORPTIVITY,
                             'reflectivity': kernel.REFLECTIVITY}
        payload['convergence'] = convergence
    else:
        payload['load_model'] = traction['load_model']
        payload['traction'] = traction
        payload['guards'].update({
            'srp_fields_absent': True,
            'external_iteration_not_required': True,
            'surface_frozen': True,
        })
    payload['contract_sha256'] = sc.canonical_sha256(payload)
    return payload


def _validate_contract_v2(contract: dict) -> dict:
    if contract.get('support_model') != SUPPORT_MODEL:
        _fail('unexpected support model')
    if contract.get('load_model') != LOAD_MODEL_FIXED_TRACTION:
        _fail('unexpected v2 load model')
    for key in ('ray', 'convergence', 'optics'):
        if key in contract:
            _fail('v2 contract must not contain %r' % key)
    traction = contract.get('traction')
    if not isinstance(traction, dict):
        _fail('v2 contract lacks traction')
    if traction.get('load_model') != LOAD_MODEL_FIXED_TRACTION:
        _fail('traction load_model differs')
    magnitude = _finite(traction.get('magnitude_Pa'), 'traction.magnitude_Pa')
    if magnitude <= 0.0:
        _fail('traction magnitude must be positive')
    direction = np.asarray(traction.get('direction_global'), dtype=float)
    if direction.shape != (3,) or not math.isclose(
            float(np.linalg.norm(direction)), 1.0, rel_tol=0.0, abs_tol=1e-12):
        _fail('traction direction must be a unit vector')
    if traction.get('follower') is not False or traction.get('constant_resultant') is not False:
        _fail('traction must be non-follower with constant_resultant=false')
    if traction.get('area_basis') != 'current' or traction.get('coordinate_system') != 'global':
        _fail('traction must use current area in global coordinates')
    if traction.get('distribution') != 'uniform':
        _fail('traction distribution must be uniform')
    origin = np.asarray(traction.get('reference_point_global'), dtype=float)
    if origin.shape != (3,) or not np.all(np.isfinite(origin)):
        _fail('traction reference_point_global must be finite')
    surface = traction.get('surface')
    if not isinstance(surface, dict):
        _fail('traction lacks surface')
    stored_digest = surface.get('digest')
    payload = {key: value for key, value in surface.items() if key != 'digest'}
    if stored_digest != sc.canonical_sha256(payload):
        _fail('traction surface digest mismatch')
    labels = surface.get('element_labels')
    if not isinstance(labels, list) or not labels:
        _fail('traction surface membership is empty')
    if len(labels) != len(set(int(v) for v in labels)):
        _fail('traction surface membership has duplicates')
    if int(surface.get('element_count', -1)) != len(labels):
        _fail('traction surface element_count differs')
    if surface.get('side') not in ('SPOS', 'SNEG'):
        _fail('traction surface side must be SPOS or SNEG')
    if not surface.get('name') or not surface.get('elset_name'):
        _fail('traction surface name/elset are empty')
    _validate_screening(contract.get('screening', {}))
    _validate_budget(contract.get('submission_budget', {}))
    anchors = contract.get('anchors', {})
    if not isinstance(anchors, dict) or not anchors:
        _fail('contract has no anchor coverage')
    if not isinstance(contract.get('edge_nodes'), list):
        _fail('contract has no edge-node diagnostic set')
    ends = contract.get('ends', [])
    if not isinstance(ends, list) or not ends:
        _fail('contract has no ends')
    for end in ends:
        if end.get('end_set') not in anchors:
            _fail('end %r is missing from anchor coverage' % end.get('id'))
    end_by_id = {end['id']: end for end in ends}
    stages = _validate_stage_graph(
        [_validate_stage(stage, index, end_by_id, 'v2')
         for index, stage in enumerate(contract.get('stages', []))], 'v2')
    if [stage['id'] for stage in stages] != [stage['id'] for stage in contract['stages']]:
        _fail('contract stages are not normalised')
    if contract.get('native_submission_approved') is not False:
        _fail('preparation contract must not grant native approval')
    screening = _validate_screening(contract.get('screening', {}))
    if contract.get('guards', {}).get('screening_unapproved') != (not screening['approved']):
        _fail('screening guard is inconsistent with the screening flag')
    payload = dict(contract)
    digest = payload.pop('contract_sha256', None)
    if digest != sc.canonical_sha256(payload):
        _fail('contract digest mismatch')
    return contract


def validate_contract(contract: dict) -> dict:
    if contract.get('schema') == SCHEMA_V2:
        return _validate_contract_v2(contract)
    if contract.get('schema') != SCHEMA:
        _fail('unexpected contract schema')
    if contract.get('support_model') != SUPPORT_MODEL:
        _fail('unexpected support model')
    payload = dict(contract)
    digest = payload.pop('contract_sha256', None)
    if digest != sc.canonical_sha256(payload):
        _fail('contract digest mismatch')
    if contract.get('native_submission_approved') is not False:
        _fail('preparation contract must not grant native approval')
    screening = _validate_screening(contract.get('screening', {}))
    if contract.get('guards', {}).get('screening_unapproved') != (not screening['approved']):
        _fail('screening guard is inconsistent with the screening flag')
    _validate_budget(contract.get('submission_budget', {}))
    _validate_convergence(contract.get('convergence', {}))
    anchors = contract.get('anchors', {})
    if not isinstance(anchors, dict) or not anchors:
        _fail('contract has no anchor coverage')
    if not isinstance(contract.get('edge_nodes'), list):
        _fail('contract has no edge-node diagnostic set')
    ends = contract.get('ends', [])
    if not isinstance(ends, list) or not ends:
        _fail('contract has no ends')
    for end in ends:
        if end.get('end_set') not in anchors:
            _fail('end %r is missing from anchor coverage' % end.get('id'))
    end_by_id = {end['id']: end for end in ends}
    stages = _validate_stage_graph([_validate_stage(stage, index, end_by_id)
                                    for index, stage in enumerate(contract.get('stages', []))])
    if [stage['id'] for stage in stages] != [stage['id'] for stage in contract['stages']]:
        _fail('contract stages are not normalised')
    return contract


def _cload_entries(deck: sc.Deck, step_name: str) -> List[dict]:
    entries: List[dict] = []
    inside = False
    for block in deck.blocks:
        if block.name == 'step' and block.params.get('name') == step_name:
            inside = True
            continue
        if block.name == 'end step' and inside:
            break
        if not inside or block.name != 'cload':
            continue
        for line_no, text in block.data():
            parts = [part.strip() for part in text.split(',')]
            if len(parts) < 3:
                _fail('malformed CLOAD row at line %d' % line_no)
            target = parts[0]
            label = int(target.rsplit('.', 1)[-1])
            dof = int(parts[1])
            value = _finite(parts[2], 'CLOAD value at line %d' % line_no)
            entries.append({'target': target, 'label': label, 'dof': dof,
                            'value': value, 'line': line_no,
                            'op': str(block.params.get('op', 'mod')).lower()})
    return entries


def _transform_map(deck: sc.Deck) -> Dict[str, dict]:
    transforms: Dict[str, dict] = {}
    for block in deck.transforms:
        nset = block.params.get('nset') or block.params.get('name')
        if not nset:
            _fail('*Transform lacks nset at line %d' % block.keyword_line)
        rows = block.data()
        if len(rows) != 1:
            _fail('*Transform %r must have exactly one data row' % nset)
        if nset in transforms:
            _fail('duplicate *Transform for %r' % nset)
        values = [_finite(token, 'transform value')
                  for token in rows[0][1].split(',') if token.strip()]
        if len(values) != 6:
            _fail('*Transform %r must have six axis components' % nset)
        transforms[nset] = {'keyword_line': block.keyword_line,
                            'type': str(block.params.get('type', '')).strip().upper(),
                            'scope': deck.transform_scopes.get(block.keyword_line),
                            'x': values[:3], 'y': values[3:]}
    return transforms


def _constraint_signature(deck: sc.Deck) -> dict:
    return {
        'couplings': [(coupling['name'], coupling['ref_node'], coupling['surface'],
                       coupling['distributing']) for coupling in deck.couplings],
        'ties': [(tie['name'], tuple(tie['surfaces']), tie['params'])
                 for tie in deck.ties],
        'surfaces': deck.surfaces,
    }


def _expected_steps(contract: dict, stage_id: str) -> List[str]:
    return [contract['base_step']['name']] + [stage['step_name']
                                             for stage in stage_chain(contract, stage_id)]


def validate_stage_deck(path: Path, contract: dict, stage_id: str) -> dict:
    validate_contract(contract)
    if contract.get('schema') == SCHEMA_V2:
        return _validate_stage_deck_v2(path, contract, stage_id)
    path = Path(path)
    deck = sc.parse_deck(path)
    source = sc.parse_deck(Path(contract['source']['path']))
    expected_steps = _expected_steps(contract, stage_id)
    if deck.steps != expected_steps:
        _fail('stage %s step list %r != expected %r'
              % (stage_id, deck.steps, expected_steps))
    if any(record.op == 'new' for record in deck.boundaries):
        _fail('stage %s contains *Boundary, OP=NEW' % stage_id)
    if deck.amplitudes:
        _fail('stage %s contains *Amplitude' % stage_id)
    if deck.restart_read:
        _fail('stage %s contains *Restart, read' % stage_id)
    if deck.spring_blocks:
        _fail('stage %s contains *Spring/*Dashpot' % stage_id)
    if deck.unexpected_constraints:
        _fail('stage %s contains unexpected constraints' % stage_id)

    transforms = _transform_map(deck)
    for end in contract['ends']:
        expected = end['local_frame']
        if end['end_set'] not in transforms:
            _fail('stage %s lacks *Transform for %s' % (stage_id, end['end_set']))
        actual = transforms[end['end_set']]
        resolved = deck.resolve_nset(end['end_set'])
        expected_node = [(end['instance'], int(end['node_label']))]
        if resolved != expected_node:
            _fail('stage %s transform set %s resolves to %r, expected %r'
                  % (stage_id, end['end_set'], resolved, expected_node))
        if actual.get('type') != 'R':
            _fail('stage %s transform type for %s is %r, expected R'
                  % (stage_id, end['end_set'], actual.get('type')))
        if actual.get('scope') != 'assembly':
            _fail('stage %s transform for %s is outside the assembly'
                  % (stage_id, end['end_set']))
        if not np.allclose(actual['x'], expected['x'], atol=1e-9):
            _fail('stage %s transform X differs for %s' % (stage_id, end['end_set']))
        if not np.allclose(actual['y'], expected['y'], atol=1e-9):
            _fail('stage %s transform Y differs for %s' % (stage_id, end['end_set']))
    allowed_transform_sets = {end['end_set'] for end in contract['ends']}
    extra = set(transforms) - allowed_transform_sets
    if extra:
        _fail('stage %s has unexpected transforms %s' % (stage_id, sorted(extra)))

    totals, changed = _validate_boundary_lineage(deck, source, contract, stage_id)
    stage = next(item for item in contract['stages'] if item['id'] == stage_id)
    if stage['load_policy'] == 'srp':
        entries = _cload_entries(deck, stage['step_name'])
        if not entries:
            _fail('stage %s has no SRP CLOAD entries' % stage_id)
    else:
        entries = _cload_entries(deck, stage['step_name'])
        if entries:
            _fail('stage %s must not contain CLOAD entries' % stage_id)
    cload_blocks = [block for block in deck.blocks
                    if block.name == 'cload' and block.keyword_line > deck.blocks[
                        next(i for i, b in enumerate(deck.blocks)
                             if b.name == 'step' and b.params.get('name') == stage['step_name'])
                    ].keyword_line]
    if any(str(block.params.get('op', 'mod')).lower() != 'new' for block in cload_blocks):
        _fail('stage %s CLOAD must use op=NEW' % stage_id)

    stage_stress_count = _validate_initial_stress(deck, contract, stage_id)

    if _constraint_signature(deck) != _constraint_signature(source):
        _fail('stage %s changed coupling/tie/surface membership' % stage_id)

    return {
        'schema': STAGE_SCHEMA,
        'stage': stage_id,
        'steps': deck.steps,
        'effective_totals_m': {key: float(value) for key, value in totals.items()},
        'changed_ends': sorted(changed),
        'cload_entries': len(entries),
        'transforms': sorted(transforms),
        'initial_stress_rows': stage_stress_count,
        'guards': {
            'step_chain_ok': True,
            'transforms_ok': True,
            'boundaries_ok': True,
            'cload_op_new': True,
            'initial_stress_ok': True,
            'constraints_unchanged': True,
        },
    }


def _surface_block_map(deck: sc.Deck) -> dict:
    result = {}
    for block in deck.blocks:
        if block.name != 'surface':
            continue
        name = block.params.get('name')
        rows = []
        for line_no, text in block.data():
            tokens = [token.strip() for token in text.split(',')]
            rows.append({'set': tokens[0] if tokens else '',
                         'side': tokens[1].upper() if len(tokens) > 1 and tokens[1] else None,
                         'line': line_no})
        result[name] = {'type': str(block.params.get('type', '')).upper(),
                        'rows': rows, 'keyword_line': block.keyword_line}
    return result


def _step_load_blocks(deck: sc.Deck, step_name: str) -> list:
    inside = False
    blocks = []
    for block in deck.blocks:
        if block.name == 'step' and block.params.get('name') == step_name:
            inside = True
            continue
        if block.name == 'end step' and inside:
            break
        if inside and block.name in ('cload', 'dsload', 'dload'):
            blocks.append(block)
    return blocks


def _step_block(deck: sc.Deck, step_name: str) -> sc.Block:
    matches = [block for block in deck.blocks
               if block.name == 'step' and block.params.get('name') == step_name]
    if len(matches) != 1:
        _fail('expected exactly one *Step named %r' % step_name)
    return matches[0]


def _effective_traction_load(deck: sc.Deck, through_step: str) -> dict:
    if through_step not in deck.steps:
        _fail('terminal step %r is absent' % through_step)
    active = {}
    for step_name in deck.steps[:deck.steps.index(through_step) + 1]:
        for block in _step_load_blocks(deck, step_name):
            if block.name in ('cload', 'dload'):
                _fail('%s contains unsupported %s' % (step_name, block.name))
            if block.name != 'dsload':
                continue
            op = str(block.params.get('op', 'mod')).lower()
            if op == 'new':
                active = {}
            elif op != 'mod':
                _fail('%s *DSLOAD uses unsupported OP=%s' % (step_name, op))
            for line_no, text in block.data():
                tokens = [token.strip() for token in text.split(',')]
                if len(tokens) < 6:
                    _fail('malformed *DSLOAD row at line %d' % line_no)
                surface, load_type = tokens[0], tokens[1].upper()
                if load_type != 'TRVEC':
                    _fail('%s *DSLOAD uses %s, not TRVEC' % (step_name, load_type))
                try:
                    magnitude = float(tokens[2])
                    direction = [float(v) for v in tokens[3:6]]
                except (TypeError, ValueError):
                    _fail('non-numeric *DSLOAD data at line %d' % line_no)
                active[surface] = {'surface': surface, 'type': 'TRVEC',
                                   'magnitude_Pa': magnitude,
                                   'direction_global': direction,
                                   'step_defined': step_name}
    return active


def _validate_stage_deck_v2(path: Path, contract: dict, stage_id: str) -> dict:
    path = Path(path)
    deck = sc.parse_deck(path)
    source = sc.parse_deck(Path(contract['source']['path']))
    expected_steps = _expected_steps(contract, stage_id)
    if deck.steps != expected_steps:
        _fail('stage %s step list %r != expected %r'
              % (stage_id, deck.steps, expected_steps))
    if any(record.op == 'new' for record in deck.boundaries):
        _fail('stage %s contains *Boundary, OP=NEW' % stage_id)
    if deck.amplitudes:
        _fail('stage %s contains *Amplitude' % stage_id)
    if deck.restart_read:
        _fail('stage %s contains *Restart, read' % stage_id)
    if deck.spring_blocks:
        _fail('stage %s contains *Spring/*Dashpot' % stage_id)
    if deck.unexpected_constraints:
        _fail('stage %s contains unexpected constraints' % stage_id)

    traction = contract['traction']
    surface = traction['surface']
    surface_name = surface['name']
    elset_name = surface['elset_name']
    side = surface['side']
    surfaces = _surface_block_map(deck)
    if surface_name not in surfaces:
        _fail('stage %s lacks the load surface %r' % (stage_id, surface_name))
    entry = surfaces[surface_name]
    if entry['type'] != 'ELEMENT':
        _fail('load surface %r must be type=ELEMENT' % surface_name)
    if len(entry['rows']) != 1:
        _fail('load surface %r must contain exactly one face row' % surface_name)
    row = entry['rows'][0]
    if row['set'] != elset_name or row['side'] != side:
        _fail('load surface %r row must be %r, %s' % (surface_name, elset_name, side))
    if surface_name in _surface_block_map(source):
        _fail('source deck already contains the load surface')
    assembly = deck.assembly_elsets.get(elset_name)
    if assembly is None or assembly.get('instance') != surface['instance']:
        _fail('load elset %r is missing or not on the membrane instance' % elset_name)
    if sorted(int(v) for v in assembly['labels']) != surface['element_labels']:
        _fail('load elset membership differs from the contract')
    if elset_name in source.assembly_elsets:
        _fail('source deck already contains the load elset')
    membrane_part = deck.parts[contract['membrane']['part']]
    membrane_labels = sorted(int(label) for label, _, _ in membrane_part['elements'])
    if membrane_labels != surface['element_labels']:
        _fail('load surface does not cover every membrane element exactly once')

    base_step = contract['base_step']['name']
    for step_name in expected_steps:
        blocks = _step_load_blocks(deck, step_name)
        if step_name == base_step:
            if blocks:
                _fail('base step must not contain distributed loads')
        elif step_name == 'Step-ACT-P':
            if blocks:
                _fail('ACT-P must not contain distributed loads')
        elif step_name == 'Step-ACT-N':
            dsloads = [block for block in blocks if block.name == 'dsload']
            others = [block for block in blocks if block.name not in ('dsload',)]
            if len(dsloads) != 1 or others:
                _fail('ACT-N must contain exactly one *DSLOAD and no other load blocks')
            block = dsloads[0]
            if str(block.params.get('op', '')).lower() != 'mod':
                _fail('ACT-N *DSLOAD must use OP=MOD')
            if str(block.params.get('follower', '')).lower() not in ('no', 'false', '0'):
                _fail('ACT-N *DSLOAD must use FOLLOWER=NO')
            if str(block.params.get('constant resultant', '')).lower() not in ('no', 'false', '0'):
                _fail('ACT-N *DSLOAD must use CONSTANT RESULTANT=NO')
            rows = block.data()
            if len(rows) != 1:
                _fail('ACT-N *DSLOAD must have exactly one data row')
            tokens = [token.strip() for token in rows[0][1].split(',')]
            if len(tokens) < 6:
                _fail('ACT-N *DSLOAD data row is incomplete')
            if tokens[0] != surface_name or tokens[1].upper() != 'TRVEC':
                _fail('ACT-N *DSLOAD must use TRVEC on the frozen surface')
            try:
                q = float(tokens[2])
                direction = np.asarray([float(v) for v in tokens[3:6]], dtype=float)
            except (TypeError, ValueError):
                _fail('ACT-N *DSLOAD has non-numeric magnitude/direction')
            if not math.isclose(q, traction['magnitude_Pa'], rel_tol=0.0, abs_tol=1e-15):
                _fail('ACT-N *DSLOAD magnitude differs from the contract')
            if not np.allclose(direction, traction['direction_global'], atol=1e-12):
                _fail('ACT-N *DSLOAD direction differs from the contract')
            step_block = _step_block(deck, step_name)
            if str(step_block.params.get('amplitude', '')).lower() != 'ramp':
                _fail('ACT-N *Step must declare AMPLITUDE=RAMP')
        else:
            if blocks:
                _fail('%s must inherit the ACT-N load without redefining/removing it'
                      % step_name)

    effective = _effective_traction_load(deck, expected_steps[-1])
    if stage_id == 'ACT-P':
        if effective:
            _fail('ACT-P deck already has an effective traction load')
        effective_report = None
    else:
        if set(effective) != {surface_name}:
            _fail('terminal deck does not retain exactly the ACT-N traction load: %s'
                  % sorted(effective))
        entry = effective[surface_name]
        if entry['type'] != 'TRVEC':
            _fail('terminal traction load is not TRVEC')
        if not math.isclose(float(entry['magnitude_Pa']), traction['magnitude_Pa'],
                            rel_tol=0.0, abs_tol=1e-15):
            _fail('terminal traction magnitude differs from the contract')
        if not np.allclose(entry['direction_global'], traction['direction_global'],
                           atol=1e-12):
            _fail('terminal traction direction differs from the contract')
        effective_report = entry

    transforms = _transform_map(deck)
    for end in contract['ends']:
        expected = end['local_frame']
        if end['end_set'] not in transforms:
            _fail('stage %s lacks *Transform for %s' % (stage_id, end['end_set']))
        actual = transforms[end['end_set']]
        resolved = deck.resolve_nset(end['end_set'])
        expected_node = [(end['instance'], int(end['node_label']))]
        if resolved != expected_node:
            _fail('stage %s transform set %s resolves to %r, expected %r'
                  % (stage_id, end['end_set'], resolved, expected_node))
        if actual.get('type') != 'R':
            _fail('stage %s transform type for %s is %r, expected R'
                  % (stage_id, end['end_set'], actual.get('type')))
        if actual.get('scope') != 'assembly':
            _fail('stage %s transform for %s is outside the assembly'
                  % (stage_id, end['end_set']))
        if not np.allclose(actual['x'], expected['x'], atol=1e-9):
            _fail('stage %s transform X differs for %s' % (stage_id, end['end_set']))
        if not np.allclose(actual['y'], expected['y'], atol=1e-9):
            _fail('stage %s transform Y differs for %s' % (stage_id, end['end_set']))
    extra = set(transforms) - {end['end_set'] for end in contract['ends']}
    if extra:
        _fail('stage %s has unexpected transforms %s' % (stage_id, sorted(extra)))

    totals, changed = _validate_boundary_lineage(deck, source, contract, stage_id)

    stage_stress_count = _validate_initial_stress(deck, contract, stage_id)

    stage_signature = _constraint_signature(deck)
    stage_signature['surfaces'] = {key: value for key, value in
                                   stage_signature['surfaces'].items()
                                   if key != surface_name}
    if stage_signature != _constraint_signature(source):
        _fail('stage %s changed coupling/tie/surface membership' % stage_id)

    return {
        'schema': STAGE_SCHEMA,
        'stage': stage_id,
        'steps': deck.steps,
        'load_model': traction['load_model'],
        'surface': surface,
        'effective_load': effective_report,
        'effective_totals_m': {key: float(value) for key, value in totals.items()},
        'changed_ends': sorted(changed),
        'dsload_steps': ['Step-ACT-N'] if 'Step-ACT-N' in expected_steps else [],
        'transforms': sorted(transforms),
        'initial_stress_rows': stage_stress_count,
        'guards': {
            'step_chain_ok': True,
            'surface_ok': True,
            'dsload_ok': True,
            'no_srp_cload': True,
            'transforms_ok': True,
            'boundaries_ok': True,
            'initial_stress_ok': True,
            'constraints_unchanged': True,
        },
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--case', required=True, type=Path)
    parser.add_argument('--base-contract', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--validate-stage', type=Path)
    parser.add_argument('--stage', choices=STAGE_IDS)
    args = parser.parse_args(argv)
    contract = build_contract(args.source, load_json(args.case),
                              base_contract_path=args.base_contract)
    write_json(args.out, contract)
    payload = {'contract': str(args.out), 'contract_sha256': contract['contract_sha256']}
    if args.validate_stage:
        if not args.stage:
            parser.error('--validate-stage requires --stage')
        payload['stage_validation'] = validate_stage_deck(args.validate_stage,
                                                          contract, args.stage)
    print(json.dumps(payload, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
