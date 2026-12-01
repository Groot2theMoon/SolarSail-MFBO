"""Append one SRP step to a derived fixed-anchor preload parent.

The preload prefix is copied byte for byte.  The appended ``Step-SRP`` mirrors
the preload's *Static/*Controls and replaces all concentrated loads with the
pinned consistent quadratic-surface SRP nodal loads.  It never inserts a
``*Boundary, OP=NEW``: the fixed-anchor support is already present from the
first preload increment.

Legacy edge-fixed parents, hold states or reference decks are rejected by
model ID, derivation digest and label set.  The legacy ``prepare_srp_case.py``
is not imported or modified.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

import support_contract as sc
from vendor import srp_load_kernel as kernel

STEP_NAME = 'Step-SRP'
FIELD_FREQUENCY = 10
PREPARE_SCHEMA = 'fixed-anchor-srp-prepare/v1'


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _provenance(text: str) -> dict:
    values = {}
    for line in text.splitlines()[:20]:
        if not line.startswith('**'):
            continue
        body = line[2:].strip()
        if body.startswith('DERIVED:'):
            values['support_model'] = body.split(':', 1)[1].strip()
        elif ':' in body:
            key, value = body.split(':', 1)
            values[key.strip().lower().replace(' ', '_')] = value.strip()
    return values


def _load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def validate_parent(parent: Path, contract: dict, derivation: dict) -> dict:
    parent = Path(parent)
    text = parent.read_text(encoding='utf-8')
    provenance = _provenance(text)
    if provenance.get('support_model') != sc.SUPPORT_MODEL:
        raise sc.ContractError('parent lacks %s provenance' % sc.SUPPORT_MODEL)
    if derivation.get('support_model') != sc.SUPPORT_MODEL:
        raise sc.ContractError('derivation is not for %s' % sc.SUPPORT_MODEL)
    if contract.get('support_model') != sc.SUPPORT_MODEL:
        raise sc.ContractError('support contract is not for %s' % sc.SUPPORT_MODEL)
    if provenance.get('source_sha256') != contract['source']['sha256']:
        raise sc.ContractError('parent provenance source digest differs from contract')
    if sha256_file(parent) != derivation['output']['sha256']:
        raise sc.ContractError('parent digest differs from derivation output')
    if derivation['source']['sha256'] != contract['source']['sha256']:
        raise sc.ContractError('derivation source digest differs from contract')
    if not str(provenance.get('removed_bc', '')).startswith(sc.REMOVAL_BC_NAME):
        raise sc.ContractError('parent provenance does not record %s removal' % sc.REMOVAL_BC_NAME)

    deck = sc.parse_deck(parent)
    if len(deck.steps) != 1 or len([b for b in deck.blocks if b.name == 'end step']) != 1:
        raise sc.ContractError('derived parent must contain exactly one step')
    if not text.rstrip().endswith('*End Step'):
        raise sc.ContractError('derived parent does not end with *End Step')
    if any(b.name == 'cload' for b in deck.blocks):
        raise sc.ContractError('derived parent already contains *Cload')
    if any(b.name == 'static' and 'riks' in b.flags for b in deck.blocks):
        raise sc.ContractError('RIKS parent is unsupported')
    if deck.restart_read:
        raise sc.ContractError('*Restart, read is unsupported')
    if any(r.name == sc.REMOVAL_BC_NAME for r in deck.boundaries):
        raise sc.ContractError('legacy %s is still present' % sc.REMOVAL_BC_NAME)

    removal_nodes = set(int(label) for label in contract['removal']['nodes'])
    membrane_instance = contract['membrane']['instance']
    removal_keys = {(membrane_instance, label, 3) for label in removal_nodes}
    ledger = sc.effective_boundary_ledger(deck)
    leftover = [entry for entry in ledger
                if (entry['instance'], entry['label'], entry['dof']) in removal_keys]
    if leftover:
        raise sc.ContractError('parent still restrains membrane-edge U3: %s' % leftover[:5])

    anchors = contract['outer_anchors']
    for target, detail in anchors.items():
        records = [r for r in deck.boundaries
                   if any(row.target == target for row in r.rows)]
        if not records:
            raise sc.ContractError('anchor set %r disappeared from parent' % target)
        covered = set()
        for record in records:
            for row in record.rows:
                if row.target == target:
                    covered.update(range(row.dof1, row.dof2 + 1))
        if not {1, 2, 3} <= covered:
            raise sc.ContractError('anchor %r lost translational restraint' % target)
    return {'provenance': provenance, 'deck': deck}


def _static_and_controls(deck: sc.Deck) -> tuple:
    static_blocks = [b for b in deck.blocks if b.name == 'static' and 'riks' not in b.flags]
    if len(static_blocks) != 1:
        raise sc.ContractError('parent must contain exactly one non-RIKS *Static')
    static = static_blocks[0]
    rows = static.data()
    if len(rows) < 1:
        raise sc.ContractError('*Static has no data line')
    period = float(rows[0][1].split(',')[1])
    if abs(period - 1.0) > 1e-12:
        raise sc.ContractError('preload step period is %r, not 1.0' % period)
    if 'stabilize' not in static.params:
        raise sc.ContractError('source *Static has no STABILIZE; refusing to invent one')
    controls = []
    for block in deck.blocks:
        if block.name != 'controls':
            continue
        if block.keyword_line < static.keyword_line:
            continue
        controls.append(deck.lines[block.keyword_line - 1])
        for line_no, text in block.data():
            controls.append(deck.lines[line_no - 1])
    if not controls:
        raise sc.ContractError('preload step has no *Controls block')
    return static, rows[0][1], controls


def _geometry_mesh(geometry: Path, contract: dict) -> tuple:
    nodes, elements, signs = kernel.load_case(geometry)
    membrane_instance = contract['membrane']['instance']
    part = _load_part(contract)
    labels = set(int(label) for label in nodes)
    expected = set(int(label) for label in part['nodes'])
    if labels != expected:
        raise sc.ContractError('geometry labels differ from the derived membrane part')
    deck_elements = sorted((label, etype, conn) for label, etype, conn in part['elements'])
    if sorted(elements) != deck_elements:
        raise sc.ContractError('geometry connectivity differs from the derived membrane part')
    return nodes, elements, signs


def _load_part(contract: dict) -> dict:
    # The contract does not embed the full mesh.  Re-parse the frozen source so
    # the geometry gate uses the same source as the contract, not a live helper.
    deck = sc.parse_deck(Path(contract['source']['path']))
    return deck.parts[contract['membrane']['part']]


def _surface_coords(deck: sc.Deck, surface: str):
    coords = []
    for instance, label in deck.surface_nodes(surface):
        if instance == sc.ASSEMBLY:
            if label not in deck.assembly_nodes:
                raise sc.ContractError('assembly surface node %d is undefined' % label)
            coords.append(np.asarray(deck.assembly_nodes[label], dtype=float))
        else:
            coords.append(np.asarray(deck.instance_point(instance, label), dtype=float))
    return coords


def frame_provenance(deck: sc.Deck, contract: dict, geometry: Path,
                     stage: str = 'deformed', reference_tolerance_m: float = 5e-3,
                     anchor_min_distance_m: float = 1e-6,
                     tie_tolerance_m: float = 1e-6) -> dict:
    """Check the frame by bound instance/labels/anchors, not by a rigid fit."""
    membrane_instance = contract['membrane']['instance']
    part = deck.parts[contract['membrane']['part']]
    transform = sc.instance_transform(deck.instances[membrane_instance])
    if not sc._orthonormal_check(transform['rotation']):
        raise sc.ContractError('membrane instance transform is not a proper rotation')
    reference = {label: sc.apply_instance_transform(deck.instances[membrane_instance], xyz)
                 for label, xyz in part['nodes'].items()}
    geometry_data = np.load(geometry)
    labels = [int(value) for value in geometry_data['node_labels']]
    if len(labels) != len(set(labels)):
        raise sc.ContractError('geometry has duplicate node labels')
    if set(labels) != set(reference):
        raise sc.ContractError('geometry label set differs from the membrane part')
    coords = geometry_data['node_xyz_m']
    order = {label: index for index, label in enumerate(labels)}
    delta = max(max(abs(float(coords[order[label]][axis]) - reference[label][axis])
                    for axis in range(3)) for label in reference)
    if stage == 'reference' and delta > reference_tolerance_m:
        raise sc.ContractError('reference geometry differs from the deck by %.3e m (gate %.3e)'
                               % (delta, reference_tolerance_m))
    if stage not in ('reference', 'deformed'):
        raise sc.ContractError('unknown geometry stage %r' % stage)

    boundary = np.array([reference[int(label)]
                         for label in contract['perimeter']['nodes']], dtype=float)
    anchors = {}
    for target, detail in contract['outer_anchors'].items():
        distances = []
        for item in detail['nodes']:
            instance, label = item
            if instance not in deck.instances:
                raise sc.ContractError('anchor instance %r is unknown' % instance)
            xyz = np.asarray(deck.instance_point(instance, label), dtype=float)
            if not np.all(np.isfinite(xyz)):
                raise sc.ContractError('anchor %s/%d has non-finite coordinates' % (instance, label))
            distances.append(float(np.min(np.linalg.norm(boundary - xyz, axis=1))))
        minimum = min(distances)
        if minimum <= anchor_min_distance_m:
            raise sc.ContractError('anchor %r is on or inside the membrane boundary (%.3e m)'
                                   % (target, minimum))
        start_target = target[:-len('ENDSET')] + 'STARTSET'
        start_distance = None
        start_nodes = None
        try:
            start_nodes = deck.resolve_nset(start_target)
        except sc.ContractError:
            start_nodes = None
        if start_nodes:
            start_distances = [
                float(np.min(np.linalg.norm(
                    boundary - np.asarray(
                        deck.assembly_nodes[label] if instance == sc.ASSEMBLY
                        else deck.instance_point(instance, label), dtype=float), axis=1)))
                for instance, label in start_nodes]
            start_distance = min(start_distances)
            # Corner cables run outboard of their tied start.  Clamp cables
            # (CL/CR) run from an interior patch to a clamp anchor, so the same
            # monotonic distance test is not applicable and is recorded only.
            corner = target in ('CABLE_LEFT_ENDSET', 'CABLE_RIGHT_ENDSET',
                                'CABLE_TOP_ENDSET')
            if corner and start_distance >= minimum:
                raise sc.ContractError('anchor %r is not farther out than its start set (%.3e >= %.3e)'
                                       % (target, start_distance, minimum))
        anchors[target] = {
            'nodes': detail['nodes'],
            'min_boundary_distance_m': minimum,
            'start_set': start_target if start_nodes else None,
            'start_min_boundary_distance_m': start_distance,
            'outer_of_start_set': ((start_distance is None) or (minimum > start_distance)),
            'outer_gate_applied': target in ('CABLE_LEFT_ENDSET', 'CABLE_RIGHT_ENDSET',
                                             'CABLE_TOP_ENDSET'),
        }

    ties = []
    for tie in deck.ties:
        first, second = tie['surfaces']
        a = _surface_coords(deck, first)
        b = _surface_coords(deck, second)
        minimum = min(float(np.min(np.linalg.norm(np.asarray(pa) - np.asarray(pb))))
                      for pa in a for pb in b)
        adjust = str(tie['params'].get('adjust', 'no')).lower() in ('yes', 'true', '1')
        if not adjust and minimum > tie_tolerance_m:
            raise sc.ContractError('tie %r surfaces are %.3e m apart without adjust'
                                   % (tie['name'], minimum))
        if adjust and minimum > 5.0:
            raise sc.ContractError('tie %r adjustment %.3e m is implausible'
                                   % (tie['name'], minimum))
        ties.append({'name': tie['name'], 'min_surface_distance_m': minimum,
                     'adjust': adjust,
                     'note': ('pre-adjustment distance; Abaqus adjust=yes closes it during '
                              'tie creation, so this is not a native-coordinate claim')})

    return {
        'stage': stage,
        'membrane_instance': membrane_instance,
        'instance_transform': transform,
        'rotation_orthonormal': True,
        'reference_labels': len(reference),
        'reference_coordinate_delta_m': delta,
        'reference_coordinate_gate_m': reference_tolerance_m if stage == 'reference' else None,
        'rigid_fit_used': False,
        'anchors': anchors,
        'ties': ties,
    }


def _hold_receipt_check(receipt: Path, state: Path, contract: dict, derivation: dict) -> dict:
    payload = _load_json(receipt)
    if payload.get('support_model') != sc.SUPPORT_MODEL:
        raise sc.ContractError('hold receipt is not for %s' % sc.SUPPORT_MODEL)
    if payload.get('parent_sha256') != derivation['output']['sha256']:
        raise sc.ContractError('hold receipt parent digest differs from derivation')
    if payload.get('success') is not True:
        raise sc.ContractError('hold receipt is not a success')
    if not payload.get('step'):
        raise sc.ContractError('hold receipt step is missing')
    z = np.load(state)
    if 'labels' not in z.files:
        raise sc.ContractError('hold state has no labels array')
    labels = np.asarray(z['labels'], dtype=np.int64)
    if labels.ndim != 1 or len(labels) != len(set(int(v) for v in labels)):
        raise sc.ContractError('hold state labels are missing or duplicated')
    if hashlib.sha256(labels.tobytes()).hexdigest() != payload.get('labels_sha256'):
        raise sc.ContractError('hold state label digest differs from receipt')
    step_key = payload['step'] + '__U'
    if step_key not in z.files:
        raise sc.ContractError('hold state lacks %s' % step_key)
    if not np.all(np.isfinite(z[step_key])):
        raise sc.ContractError('hold state displacement contains non-finite values')
    return payload


def build_step(static_keyword: str, static_data: str, factor: float,
               load_lines: list, controls: list) -> list:
    keyword = static_keyword.rstrip()
    if 'stabilize' not in keyword.lower():
        raise sc.ContractError('source *Static has no STABILIZE')
    keyword = keyword + ', factor=%.10g' % factor
    block = ['**',
             '** STEP: %s  (generated by prepare_fixed_anchor_srp.py)' % STEP_NAME,
             '**',
             '*Step, name=%s, nlgeom=YES, inc=10000' % STEP_NAME,
             keyword,
             static_data]
    block += list(controls)
    block += ['**',
              '** SOLAR RADIATION PRESSURE: consistent quadratic-surface nodal loads',
              '**',
              '*Cload, op=NEW']
    block += list(load_lines)
    block += ['**',
              '** OUTPUT REQUESTS',
              '**',
              '*Output, field, frequency=%d' % FIELD_FREQUENCY,
              '*Node Output',
              'COORD, RF, U',
              '*Element Output, directions=YES',
              'COORD, E, EVOL, S',
              '*Output, history, variable=PRESELECT',
              '*Energy Output',
              'ALLIE, ALLSE, ALLSD, ALLKE, ETOTAL',
              '*End Step']
    return block


def parse_cload_block(text: str, step_marker: str = STEP_NAME) -> dict:
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith('*Step, name=' + step_marker))
    values = {}
    inside = False
    for line in lines[start:]:
        low = line.lower()
        if low.startswith('*cload'):
            inside = True
            continue
        if low.startswith('*'):
            inside = False
            continue
        if inside and line and not line.startswith('**'):
            parts = [part for part in line.replace(',', ' ').split() if part]
            node = int(parts[0].rsplit('.', 1)[-1])
            dof, value = int(parts[1]), float(parts[2])
            if (node, dof) in values:
                raise sc.ContractError('duplicate CLOAD entry for %d/%d' % (node, dof))
            values[(node, dof)] = value
    return values


def prepare(parent: Path, geometry: Path, out: Path, ray, factor: float, case_id: str,
            ledger_path: Path, contract_path: Path, derivation_path: Path,
            hold: bool = False, geometry_stage: str = 'deformed',
            reference_deck: Path = None, hold_state: Path = None,
            hold_receipt: Path = None, frame_tolerance: float = 5e-3) -> dict:
    parent = Path(parent)
    out = Path(out)
    if out.exists():
        raise FileExistsError('refusing to overwrite %s' % out)
    contract = _load_json(contract_path)
    derivation = _load_json(derivation_path)
    validated = validate_parent(parent, contract, derivation)
    deck = validated['deck']
    if reference_deck is not None:
        reference_text = Path(reference_deck).read_text(encoding='utf-8')
        if not reference_text.startswith('** DERIVED: ' + sc.SUPPORT_MODEL):
            raise sc.ContractError('reference deck is not a derived fixed-anchor deck')
    if hold_state is not None:
        if hold_receipt is None:
            raise sc.ContractError('hold state supplied without a receipt')
        _hold_receipt_check(hold_receipt, hold_state, contract, derivation)

    nodes, elements, signs = _geometry_mesh(geometry, contract)
    frame = frame_provenance(deck, contract, geometry, stage=geometry_stage,
                             reference_tolerance_m=frame_tolerance)

    static, static_data, controls = _static_and_controls(deck)
    static_keyword = deck.lines[static.keyword_line - 1]
    forces, per_element = kernel.surface_loads(nodes, elements, signs, ray=ray)
    f_total, m_total = kernel.totals(nodes, forces)
    f_check = np.zeros(3)
    area_check = 0.0
    for eid, etype, conn in elements:
        xyz = [nodes[label] for label in conn]
        _, f_i, _, a_i, _ = kernel._element_integral(xyz, etype, ray, signs[eid], 'check')
        f_check += f_i
        area_check += a_i
    area = sum(value['area_m2'] for value in per_element.values())
    rule_delta = float(np.linalg.norm(f_check - f_total) / max(np.linalg.norm(f_check), 1e-30))
    if rule_delta > 1e-4:
        raise sc.ContractError('quadrature rules disagree by %.3e' % rule_delta)

    membrane_instance = contract['membrane']['instance']
    load_lines = [] if hold else kernel.cload_lines(forces, sorted(forces),
                                                    prefix=membrane_instance + '.')
    if not hold and not load_lines:
        raise sc.ContractError('kernel produced no load lines')
    appended = build_step(static_keyword, static_data, factor, load_lines, controls)
    raw = parent.read_bytes()
    text = raw.decode('utf-8', errors='strict')
    body = '\n'.join(appended) + '\n'
    if not raw.endswith(b'\n'):
        body = '\n' + body
    new_text = text + body
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(new_text, encoding='utf-8', newline='\n')

    written = out.read_text(encoding='utf-8')
    if not written.startswith(text):
        raise sc.ContractError('written deck does not preserve the derived parent prefix')
    written_deck = sc.parse_deck(out)
    if len(written_deck.steps) != 2:
        raise sc.ContractError('unexpected step structure after append')
    applied = parse_cload_block(written)
    f_applied = np.zeros(3)
    for (label, dof), value in applied.items():
        f_applied[dof - 1] += value
    if hold:
        if applied:
            raise sc.ContractError('hold deck contains concentrated loads')
        f_applied = np.zeros(3)
    else:
        if not np.allclose(f_applied, f_total, rtol=1e-9, atol=1e-16):
            raise sc.ContractError('applied CLOAD sum differs from kernel resultant')
        if len(applied) != 3 * len(forces):
            raise sc.ContractError('not every node/dof was written exactly once')

    ledger = {
        'schema': PREPARE_SCHEMA,
        'support_model': sc.SUPPORT_MODEL,
        'case': case_id,
        'mode': 'hold' if hold else 'srp',
        'parent': {'path': str(parent), 'sha256': sha256_file(parent),
                   'bytes': parent.stat().st_size,
                   'derivation_sha256': derivation['output']['sha256'],
                   'contract_sha256': contract.get('contract_sha256')},
        'output': {'path': str(out), 'sha256': sha256_file(out),
                   'bytes': out.stat().st_size, 'appended_lines': len(appended)},
        'geometry': {'path': str(geometry), 'sha256': sha256_file(geometry),
                     'stage': geometry_stage, 'labels': len(nodes)},
        'step': {'name': STEP_NAME, 'static': appended[4], 'data_line': static_data,
                 'controls': controls,
                 'boundary_op_new_injected': False},
        'frame_provenance': frame,
        'loads': {'nodes_loaded': len(forces), 'dof_lines': len(load_lines),
                  'resultant_force_N': f_total.tolist(),
                  'resultant_moment_Nm': m_total.tolist(),
                  'total_area_m2': area, 'check_rule_area_m2': area_check,
                  'check_rule_force_N': f_check.tolist(),
                  'rule_relative_delta': rule_delta,
                  'min_incidence_cosine': min(value['min_incidence_cosine']
                                              for value in per_element.values())},
        'optics': {'P_N_per_m2': kernel.P_SRP, 'absorptivity': kernel.ABSORPTIVITY,
                   'reflectivity': kernel.REFLECTIVITY, 'ray': list(ray),
                   'factor': factor},
        'guards': {'parent_prefix_identical': True,
                   'derived_contract_bound': True,
                   'legacy_parent_rejected': True,
                   'stabilize_present': 'stabilize' in appended[4].lower(),
                   'factor_present': 'factor=' in appended[4].lower(),
                   'boundary_op_new_absent': not any(
                       r.op == 'new' for r in written_deck.boundaries),
                   'direct_edge_u3_absent': not any(
                       r.name == sc.REMOVAL_BC_NAME for r in written_deck.boundaries)},
    }
    if not ledger['guards']['factor_present']:
        raise sc.ContractError('factor was not written')
    sc.write_json(ledger_path, ledger)
    return ledger


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent', required=True, type=Path)
    parser.add_argument('--geometry', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--ray', default='0,0,-1')
    parser.add_argument('--factor', required=True, type=float)
    parser.add_argument('--case', required=True)
    parser.add_argument('--ledger', required=True, type=Path)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--derivation', required=True, type=Path)
    parser.add_argument('--hold', action='store_true')
    parser.add_argument('--geometry-stage', default='deformed',
                        choices=('reference', 'deformed'))
    parser.add_argument('--reference-deck', type=Path)
    parser.add_argument('--hold-state', type=Path)
    parser.add_argument('--hold-receipt', type=Path)
    parser.add_argument('--frame-tolerance', type=float, default=5e-3)
    args = parser.parse_args(argv)
    ray = tuple(float(value) for value in args.ray.split(','))
    ledger = prepare(args.parent, args.geometry, args.out, ray, args.factor, args.case,
                     args.ledger, args.contract, args.derivation, hold=args.hold,
                     geometry_stage=args.geometry_stage,
                     reference_deck=args.reference_deck,
                     hold_state=args.hold_state, hold_receipt=args.hold_receipt,
                     frame_tolerance=args.frame_tolerance)
    print(json.dumps({'case': args.case, 'output': ledger['output'],
                      'loads': ledger['loads'], 'frame': ledger['frame_provenance']},
                     indent=2)[:4000])
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
