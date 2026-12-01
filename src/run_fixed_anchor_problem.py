"""Run the fixed-anchor cable-supported SRP problem with explicit contracts.

Separated from ``a5_run_problem.py`` on purpose:

* load and shape convergence are evaluated together, on two consecutive
  trials with a valid native receipt;
* optical stability is report-only and cannot change the coupling boolean;
* mechanical screening is a separate status, never inferred from convergence;
* submission caps and one active job are enforced before launch;
* resume requires a receipt binding model/parent/ray/labels/digests;
* native success is read from ``.sta``/``.msg``/``.dat``/``.odb``, never from
  an SSH stdout ``COMPLETED`` substring.

Modes:
    --mode preload   submit the derived one-step preload parent and screen it
    --mode srp       run the SRP fixed-point loop

Native execution is not performed by the portable tests.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import support_contract as sc
import prepare_fixed_anchor_srp as prep
from vendor import srp_load_kernel as kernel

DRIVER_SCHEMA = 'fixed-anchor-driver/v1'
STATE_RECEIPT_SCHEMA = 'fixed-anchor-state-receipt/v1'
DEFAULT_SHAPE_RESOLUTION_M = 1e-12


class DriverError(RuntimeError):
    pass


class PreflightError(DriverError):
    pass


class BudgetExhausted(DriverError):
    pass


class ActiveJobError(DriverError):
    pass


class StateReceiptError(DriverError):
    pass


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat().replace('+00:00', 'Z')


def load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write_json(path: Path, payload) -> None:
    sc.write_json(path, payload)


# ---- submission budget ---------------------------------------------------
class SubmissionLedger:
    """Run-global + case-local submission cap with a single active job."""

    def __init__(self, path: Path, global_cap: int, case_cap: int):
        self.path = Path(path)
        if global_cap <= 0 or case_cap <= 0:
            raise DriverError('submission caps must be positive')
        self.global_cap = int(global_cap)
        self.case_cap = int(case_cap)
        if self.path.exists():
            self.payload = load_json(self.path)
            if self.payload.get('global_cap') != self.global_cap:
                raise DriverError('ledger global cap %r differs from config %r'
                                  % (self.payload.get('global_cap'), self.global_cap))
            if self.payload.get('case_cap') != self.case_cap:
                raise DriverError('ledger case cap %r differs from config %r'
                                  % (self.payload.get('case_cap'), self.case_cap))
        else:
            self.payload = {
                'schema': 'fixed-anchor-submission-ledger/v1',
                'global_cap': self.global_cap,
                'case_cap': self.case_cap,
                'global_used': 0,
                'case_used': 0,
                'active': None,
                'submissions': [],
            }

    def _save(self) -> None:
        write_json(self.path, self.payload)

    def check(self) -> None:
        if self.payload.get('active'):
            raise ActiveJobError('an active submission exists: %r' % self.payload['active'])
        if int(self.payload['global_used']) >= self.global_cap:
            raise BudgetExhausted('global submission cap %d is exhausted' % self.global_cap)
        if int(self.payload['case_used']) >= self.case_cap:
            raise BudgetExhausted('case submission cap %d is exhausted' % self.case_cap)

    def begin(self, job: str, kind: str) -> dict:
        self.check()
        entry = {'job': job, 'kind': kind, 'status': 'started',
                 'started_utc': _utc_now(), 'finished_utc': None, 'receipt': None}
        self.payload['submissions'].append(entry)
        self.payload['global_used'] = int(self.payload['global_used']) + 1
        self.payload['case_used'] = int(self.payload['case_used']) + 1
        self.payload['active'] = {'job': job, 'kind': kind, 'started_utc': entry['started_utc']}
        self._save()
        return entry

    def finish(self, job: str, status: str, receipt=None) -> None:
        active = self.payload.get('active')
        if not active or active.get('job') != job:
            raise DriverError('finish without a matching active job %r' % job)
        for entry in reversed(self.payload['submissions']):
            if entry['job'] == job and entry['status'] == 'started':
                entry['status'] = status
                entry['finished_utc'] = _utc_now()
                entry['receipt'] = receipt
                break
        self.payload['active'] = None
        self._save()

    def summary(self) -> dict:
        return {'global_cap': self.global_cap, 'case_cap': self.case_cap,
                'global_used': int(self.payload['global_used']),
                'case_used': int(self.payload['case_used']),
                'active': self.payload.get('active')}


# ---- native receipt ------------------------------------------------------
def verify_native_receipt(directory: Path, job: str) -> dict:
    directory = Path(directory)
    paths = {suffix: directory / (job + suffix)
             for suffix in ('.sta', '.msg', '.dat', '.odb', '.lck')}
    detail = {'job': job, 'directory': str(directory), 'files': {}}
    for suffix, path in paths.items():
        detail['files'][suffix] = {'exists': path.exists(),
                                   'bytes': path.stat().st_size if path.exists() else 0}
    sta = paths['.sta'].read_text(encoding='utf-8', errors='replace') if paths['.sta'].exists() else ''
    msg = paths['.msg'].read_text(encoding='utf-8', errors='replace') if paths['.msg'].exists() else ''
    completed = ('THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in sta.upper()
                 or 'ANALYSIS COMPLETE' in sta.upper())
    errors = [line.strip() for line in msg.splitlines()
              if '***ERROR' in line.upper() or '*** ERROR' in line.upper()]
    terminal = None
    for line in sta.splitlines():
        match = re.match(r'\s*(\d+)\s+(\d+)\s+(\d+)\s+', line)
        if match:
            terminal = {'step': int(match.group(1)), 'increment': int(match.group(2)),
                        'attempt': int(match.group(3))}
    valid = bool(completed and not errors and detail['files']['.dat']['bytes'] > 0
                 and detail['files']['.odb']['bytes'] > 0
                 and not detail['files']['.lck']['exists'])
    detail.update({'completed': completed, 'errors': errors[:20],
                   'terminal': terminal, 'valid': valid})
    return detail


def parse_damping_factor(text: str):
    patterns = (
        r'STABILIZATION\s+FACTOR\s*[=:]\s*([-+0-9.eE]+)',
        r'DAMPING\s+FACTOR\s*[=:]\s*([-+0-9.eE]+)',
        r'STABILIZE\s*[=:]\s*([-+0-9.eE]+)',
    )
    for pattern in patterns:
        match = re.search(pattern, text, re.IGNORECASE)
        if match:
            return float(match.group(1))
    return None


# ---- state receipt / label alignment ------------------------------------
def _labels_digest(labels) -> str:
    array = np.asarray(labels, dtype=np.int64)
    return hashlib.sha256(array.tobytes()).hexdigest()


def load_state(path: Path, receipt_path: Path, config: dict, contract: dict,
               derivation: dict, step: str, expected_labels=None,
               require_eligible=True):
    """Load a state NPZ only with a matching receipt; join by label."""
    path = Path(path)
    receipt_path = Path(receipt_path)
    if not path.exists():
        raise StateReceiptError('state file %s does not exist' % path)
    if not receipt_path.exists():
        raise StateReceiptError('state file %s has no receipt' % path)
    receipt = load_json(receipt_path)
    if receipt.get('schema') != STATE_RECEIPT_SCHEMA:
        raise StateReceiptError('unexpected state receipt schema')
    if receipt.get('support_model') != sc.SUPPORT_MODEL:
        raise StateReceiptError('state receipt has wrong support model')
    if receipt.get('model_id') != config.get('model_id'):
        raise StateReceiptError('state receipt model_id differs from config')
    if receipt.get('parent_sha256') != derivation['output']['sha256']:
        raise StateReceiptError('state receipt parent digest differs')
    if list(receipt.get('ray', [])) != [float(value) for value in config['ray']]:
        raise StateReceiptError('state receipt ray differs')
    if receipt.get('step') != step:
        raise StateReceiptError('state receipt step %r != %r' % (receipt.get('step'), step))
    if receipt.get('success') is not True:
        raise StateReceiptError('state receipt is not a success')
    if receipt.get('state_export_valid') is False:
        raise StateReceiptError('state receipt marks the export invalid')
    if sha256_file(path) != receipt.get('state_sha256'):
        raise StateReceiptError('state file digest differs from receipt')

    z = np.load(path)
    labels_key = 'labels__%s' % contract['membrane']['instance']
    u_key = 'terminal__%s__%s__U' % (step, contract['membrane']['instance'])
    if labels_key not in z.files or u_key not in z.files:
        raise StateReceiptError('state file lacks %s or %s' % (labels_key, u_key))
    labels = np.asarray(z[labels_key], dtype=np.int64)
    if labels.ndim != 1 or len(labels) != len(set(int(value) for value in labels)):
        raise StateReceiptError('state labels are missing or duplicated')
    if _labels_digest(labels) != receipt.get('labels_sha256'):
        raise StateReceiptError('state label digest differs from receipt')
    if expected_labels is not None:
        if set(int(value) for value in labels) != set(int(value) for value in expected_labels):
            raise StateReceiptError('state labels differ from the reference mesh')
    u = np.asarray(z[u_key], dtype=np.float64)
    if u.shape != (len(labels), 3) or not np.all(np.isfinite(u)):
        raise StateReceiptError('state U has wrong shape or non-finite values')
    if require_eligible and receipt.get('eligible_for_followup') is not True:
        raise StateReceiptError('state receipt is not eligible for follow-up')
    return {'labels': labels, 'u': u, 'receipt': receipt, 'path': path}


def _align_u3(labels_source, u_source, labels_target) -> np.ndarray:
    if set(int(value) for value in labels_source) != set(int(value) for value in labels_target):
        raise DriverError('label sets differ during U3 alignment')
    order = {int(label): index for index, label in enumerate(labels_source)}
    return np.asarray([u_source[order[int(label)]][2] for label in labels_target], dtype=np.float64)


# ---- load / shape metrics ------------------------------------------------
def compute_r_load(geometry: Path, deck: Path, ray, step_marker='Step-SRP') -> dict:
    nodes, elements, signs = kernel.load_case(geometry)
    f_new, per_element = kernel.surface_loads(nodes, elements, signs, ray=ray)
    applied = prep.parse_cload_block(Path(deck).read_text(encoding='utf-8'),
                                     step_marker=step_marker)
    numerator = 0.0
    denominator = 0.0
    for label, vector in f_new.items():
        previous = np.array([applied.get((label, 1), 0.0),
                             applied.get((label, 2), 0.0),
                             applied.get((label, 3), 0.0)])
        numerator += float(np.sum((vector - previous) ** 2))
        denominator += float(np.sum(vector ** 2))
    if denominator <= 0.0:
        return {'r_load': None, 'status': 'zero_denominator',
                'nodes': len(f_new), 'elements': len(per_element)}
    return {'r_load': math.sqrt(numerator) / math.sqrt(denominator),
            'status': 'ok', 'nodes': len(f_new), 'elements': len(per_element)}


def shape_metrics(u3_current: np.ndarray, u3_previous: np.ndarray, u3_hold: np.ndarray,
                  threshold: float = 1e-3,
                  resolution_m: float = DEFAULT_SHAPE_RESOLUTION_M) -> dict:
    step_change = float(np.max(np.abs(u3_current - u3_previous)))
    vs_hold = float(np.max(np.abs(u3_current - u3_hold)))
    warning = False
    if step_change == 0.0 and vs_hold == 0.0:
        relative = 0.0
        status = 'zero_over_zero'
    elif vs_hold == 0.0:
        relative = None
        status = 'zero_denominator'
    else:
        relative = step_change / vs_hold
        status = 'ok'
        warning = vs_hold < resolution_m
        if warning:
            status = 'resolution_warning'
    passed = relative is not None and relative <= threshold
    return {'step_change_m': step_change, 'shape_vs_hold_m': vs_hold,
            'shape_relative': relative, 'status': status,
            'resolution_warning': warning,
            'resolution_m': resolution_m,
            'threshold': threshold, 'shape_pass': bool(passed)}


def evaluate_trial(record: dict, previous_load_shape_pass: bool,
                   threshold_r: float, threshold_shape: float) -> dict:
    receipt_valid = bool(record.get('native_receipt', {}).get('valid'))
    load_pass = (record.get('r_load') is not None and record['r_load'] <= threshold_r)
    shape_pass = bool(record.get('shape', {}).get('shape_pass'))
    load_shape_pass = bool(receipt_valid and load_pass and shape_pass)
    two = bool(load_shape_pass and previous_load_shape_pass)
    record['load_pass'] = load_pass
    record['load_shape_pass'] = load_shape_pass
    record['two_consecutive'] = two
    record['coupling_converged'] = two
    return record


# ---- mechanical preflight / screening -----------------------------------
_PREFLIGHT_REQUIRED = (
    ('force_residual', ('unit', 'scale', 'abs_tolerance')),
    ('moment_residual', ('unit', 'scale', 'abs_tolerance')),
    ('anchor_displacement', ('unit', 'abs_tolerance')),
    ('cable_axial', ('compression_tolerance_N', 'tension_margin_N')),
    ('energy_ratio', ('numerator', 'denominator', 'region', 'interval',
                      'min_denominator', 'max_ratio')),
)
_NUMERIC_PREFLIGHT_KEYS = ('abs_tolerance', 'compression_tolerance_N',
                           'tension_margin_N', 'min_denominator', 'max_ratio')


def validate_mechanical_preflight(manifest: dict) -> dict:
    if not manifest or manifest.get('approved') is not True:
        raise PreflightError('mechanical preflight is not approved')
    missing = []
    for section, keys in _PREFLIGHT_REQUIRED:
        payload = manifest.get(section)
        if not isinstance(payload, dict):
            missing.append(section)
            continue
        for key in keys:
            value = payload.get(key)
            if value is None or value == '':
                missing.append('%s.%s' % (section, key))
            elif key in _NUMERIC_PREFLIGHT_KEYS:
                try:
                    number = float(value)
                except (TypeError, ValueError):
                    missing.append('%s.%s(non-numeric)' % (section, key))
                    continue
                if not math.isfinite(number):
                    missing.append('%s.%s(non-finite)' % (section, key))
                if key in ('abs_tolerance', 'compression_tolerance_N',
                           'tension_margin_N', 'min_denominator', 'max_ratio') and number < 0:
                    missing.append('%s.%s(negative)' % (section, key))
    energy = manifest.get('energy_ratio', {})
    if energy.get('interval') not in ('step', 'cumulative'):
        missing.append('energy_ratio.interval(must be step/cumulative)')
    strain = manifest.get('cable_axial', {}).get('slack_strain_threshold')
    if strain is not None:
        try:
            if not math.isfinite(float(strain)):
                missing.append('cable_axial.slack_strain_threshold(non-finite)')
        except (TypeError, ValueError):
            missing.append('cable_axial.slack_strain_threshold(non-numeric)')
    edge = manifest.get('edge_displacement')
    if not isinstance(edge, dict) or edge.get('mode') not in ('gate', 'report_only'):
        missing.append('edge_displacement.mode')
    if edge and edge.get('mode') == 'gate' and edge.get('abs_max_m') is None:
        missing.append('edge_displacement.abs_max_m')
    if missing:
        raise PreflightError('mechanical preflight lacks numeric gates: %s' % missing)
    return manifest


def _instance_field(state, step: str, instance: str, field: str):
    z = np.load(state) if not hasattr(state, 'files') else state
    key = 'terminal__%s__%s__%s' % (step, instance, field)
    labels_key = 'labels__%s' % instance
    if key not in z.files or labels_key not in z.files:
        return None, None
    return np.asarray(z[labels_key], dtype=np.int64), np.asarray(z[key], dtype=np.float64)


def _element_field(state, step: str, instance: str, field: str):
    z = np.load(state) if not hasattr(state, 'files') else state
    values_key = 'terminal__%s__%s__%s__values' % (step, instance, field)
    labels_key = 'terminal__%s__%s__%s__element_labels' % (step, instance, field)
    if values_key not in z.files or labels_key not in z.files:
        return None, None
    return (np.asarray(z[labels_key], dtype=np.int64),
            np.asarray(z[values_key], dtype=np.float64))


def _finite(array) -> bool:
    return array is not None and np.all(np.isfinite(np.asarray(array, dtype=np.float64)))


def _first_positive(text):
    for token in str(text).replace(',', ' ').split():
        try:
            value = float(token)
        except ValueError:
            continue
        if value > 0:
            return value
    return None


def _cable_area_for_instance(contract: dict, deck: sc.Deck, instance: str):
    """Derive the area from the instance's own part section, never one global guess."""
    if instance not in deck.instances:
        return None, 'instance not in deck'
    part = deck.parts[deck.instances[instance]['part']]
    part_elsets = part.get('elsets', {})
    candidates = []
    for section in part.get('sections', []):
        if section.get('type') != 'solid section':
            continue
        elset = section.get('params', {}).get('elset')
        if elset in part_elsets and part_elsets[elset]:
            area = _first_positive((section.get('rows') or [''])[0])
            if area is None:
                return None, 'section %r has no positive area' % elset
            candidates.append((elset, area))
    if not candidates:
        return None, 'no solid section matches this cable part'
    distinct = {float('%.17g' % area) for _, area in candidates}
    if len(distinct) != 1:
        return None, 'multiple section areas in one part: %s' % sorted(distinct)
    return candidates[0][1], 'section elset=%s' % candidates[0][0]


def _energy_terminal(metadata: dict, step_name: str, region_name: str) -> dict:
    """Select exactly the requested step and region; never fall back to a sibling."""
    steps = metadata.get('steps', {})
    if step_name not in steps:
        return {'status': 'missing_step', 'step': step_name, 'region': region_name,
                'ALLIE': None, 'ALLSD': None}
    step = steps[step_name]
    energy = step.get('energy', {})
    terminal = energy.get('terminal', {})
    series = energy.get('series', {})

    def lookup(table, suffix):
        exact = '%s__%s' % (region_name, suffix)
        if exact in table:
            return exact
        matches = [key for key in table if key.lower() == exact.lower()]
        if len(matches) == 1:
            return matches[0]
        return None

    allie_key = lookup(terminal, 'ALLIE')
    allsd_key = lookup(terminal, 'ALLSD')
    if allie_key is None or allsd_key is None:
        return {'status': 'missing_region', 'step': step_name, 'region': region_name,
                'ALLIE': None, 'ALLSD': None}
    try:
        allie = float(terminal[allie_key]['value'])
        allsd = float(terminal[allsd_key]['value'])
    except (KeyError, TypeError, ValueError):
        return {'status': 'malformed', 'step': step_name, 'region': region_name,
                'ALLIE': None, 'ALLSD': None}
    if not (math.isfinite(allie) and math.isfinite(allsd)):
        return {'status': 'nonfinite', 'step': step_name, 'region': region_name,
                'ALLIE': allie, 'ALLSD': allsd}

    def series_values(suffix):
        key = lookup(series, suffix)
        if key is None:
            return None
        values = series[key].get('value')
        if not values:
            return None
        return np.asarray(values, dtype=np.float64)

    allie_series = series_values('ALLIE')
    allsd_series = series_values('ALLSD')
    step_added_allie = None
    step_added_allsd = None
    if (allie_series is not None and allsd_series is not None
            and np.all(np.isfinite(allie_series)) and np.all(np.isfinite(allsd_series))):
        step_added_allie = float(allie - allie_series[0])
        step_added_allsd = float(allsd - allsd_series[0])
    terminal_ratio = None
    if allie > 0.0:
        terminal_ratio = allsd / allie
    return {'status': 'ok', 'step': step_name, 'region': region_name,
            'ALLIE': allie, 'ALLSD': allsd, 'terminal_ratio': terminal_ratio,
            'step_added_ALLIE': step_added_allie,
            'step_added_ALLSD': step_added_allsd,
            'series_available': allie_series is not None and allsd_series is not None}


def _energy_gate(metadata: dict, step: str, gate: dict) -> dict:
    energy = _energy_terminal(metadata, step, gate['region'])
    if energy['status'] != 'ok':
        energy['gate_status'] = 'unavailable'
        return energy
    if gate['numerator'] != 'ALLSD' or gate['denominator'] != 'ALLIE':
        energy['gate_status'] = 'not_evaluated'
        energy['reason'] = 'only ALLSD/ALLIE is implemented'
        return energy
    interval = gate['interval']
    min_denominator = float(gate['min_denominator'])
    if interval == 'step':
        denominator = energy['step_added_ALLIE']
        numerator = energy['step_added_ALLSD']
        if denominator is None or numerator is None:
            energy['gate_status'] = 'undefined'
            energy['reason'] = 'step-added ALLIE/ALLSD history is unavailable'
            return energy
    else:
        denominator = energy['ALLIE']
        numerator = energy['ALLSD']
    if denominator is None or not math.isfinite(denominator) or denominator <= min_denominator:
        energy['gate_status'] = 'undefined'
        energy['reason'] = 'selected denominator is at/below the valid floor'
        return energy
    ratio = numerator / denominator
    energy['gate_status'] = 'ok' if math.isfinite(ratio) else 'undefined'
    energy['selected_ratio'] = ratio
    energy['selected_numerator'] = numerator
    energy['selected_denominator'] = denominator
    energy['interval'] = interval
    energy['max_ratio'] = float(gate['max_ratio'])
    return energy


def mechanical_screen(state: Path, metadata_path: Path, contract: dict, config: dict,
                      step: str, deck: sc.Deck, applied_force=None,
                      applied_moment=None, prescribed=None,
                      prescribed_tolerance_m=None,
                      reference_point_global=None) -> dict:
    manifest = config.get('mechanical_screen', {})
    try:
        validate_mechanical_preflight(manifest)
    except PreflightError as exc:
        return {'status': 'not_evaluated', 'reason': str(exc), 'gates': {},
                'coverage': {}, 'mechanical_screen_passed': False}
    details = {}
    failures = []
    unavailable = []
    coverage = {}
    z = np.load(state)
    membrane_instance = contract['membrane']['instance']
    anchor_sets = contract['outer_anchors']
    origin = (np.zeros(3) if reference_point_global is None
              else np.asarray(reference_point_global, dtype=float))
    if origin.shape != (3,) or not _finite(origin):
        return {'status': 'not_evaluated',
                'reason': 'mechanical reference point must have three finite components',
                'gates': {}, 'coverage': {}, 'mechanical_screen_passed': False}
    force_sum = np.zeros(3)
    moment_sum = np.zeros(3)
    anchor_displacements = {}
    prescribed_checks = {}
    anchor_coordinate_sources = {}
    anchor_required = [(target, instance, int(label))
                       for target, detail in anchor_sets.items()
                       for instance, label in detail['nodes']]
    anchor_missing = []
    for target, instance, label in anchor_required:
        labels, rf = _instance_field(z, step, instance, 'RF')
        ulabels, u = _instance_field(z, step, instance, 'U')
        clabels, coord = _instance_field(z, step, instance, 'COORD')
        if rf is None or u is None:
            anchor_missing.append('%s/%d RF+U' % (instance, label))
            continue
        if not (_finite(rf) and _finite(u)):
            anchor_missing.append('%s/%d non-finite RF/U' % (instance, label))
            continue
        rf_order = {int(value): index for index, value in enumerate(labels)}
        u_order = {int(value): index for index, value in enumerate(ulabels)}
        if label not in rf_order or label not in u_order:
            anchor_missing.append('%s/%d label missing' % (instance, label))
            continue
        u_vector = np.asarray(u[u_order[label]], dtype=float)
        if coord is not None:
            coord_order = {int(value): index for index, value in enumerate(clabels)}
            if label in coord_order and _finite(coord):
                xyz = np.asarray(coord[coord_order[label]], dtype=float)
                coordinate_source = 'native_COORD'
            else:
                xyz = np.asarray(deck.instance_point(instance, label),
                                 dtype=float) + u_vector
                coordinate_source = 'reference+U'
        else:
            xyz = np.asarray(deck.instance_point(instance, label),
                             dtype=float) + u_vector
            coordinate_source = 'reference+U'
        if not _finite(xyz):
            anchor_missing.append('%s/%d non-finite coordinate' % (instance, label))
            continue
        anchor_coordinate_sources['%s/%d' % (instance, label)] = coordinate_source
        vector = rf[rf_order[label]]
        force_sum += vector
        moment_sum += np.cross(xyz - origin, vector)
        key = '%s/%d' % (instance, label)
        if prescribed and key in prescribed:
            entry = prescribed[key]
            axis = np.asarray(entry['axis'], dtype=float)
            norm = float(np.linalg.norm(axis))
            if not norm > 0.0:
                anchor_missing.append('%s prescribed axis is zero' % key)
                continue
            axis = axis / norm
            total = float(entry['total_m'])
            along = float(np.dot(u_vector, axis))
            perpendicular = float(np.linalg.norm(u_vector - along * axis))
            prescribed_checks[key] = {
                'total_m': total, 'along_m': along,
                'error_m': abs(along - total),
                'perpendicular_m': perpendicular,
                'axis': [float(v) for v in axis],
            }
        else:
            anchor_displacements[key] = float(np.linalg.norm(u_vector))
    anchor_complete = not anchor_missing
    coverage['anchor'] = {'required': len(anchor_required), 'complete': anchor_complete,
                          'missing': anchor_missing}
    if anchor_missing:
        unavailable.append('anchor coverage incomplete: %s' % anchor_missing[:5])
    applied_force = np.zeros(3) if applied_force is None else np.asarray(applied_force, dtype=float)
    applied_moment = np.zeros(3) if applied_moment is None else np.asarray(applied_moment, dtype=float)
    applied_complete = _finite(applied_force) and _finite(applied_moment)
    if not applied_complete:
        unavailable.append('applied force/moment is non-finite')
    force_residual = (float(np.linalg.norm(force_sum + applied_force))
                      if applied_complete else None)
    moment_residual = (float(np.linalg.norm(moment_sum + applied_moment))
                       if applied_complete else None)
    details['anchor_force_residual'] = {'value': force_residual,
                                        'unit': manifest['force_residual']['unit'],
                                        'scale': manifest['force_residual']['scale'],
                                        'tolerance': float(manifest['force_residual']['abs_tolerance'])}
    details['anchor_moment_residual'] = {'value': moment_residual,
                                         'unit': manifest['moment_residual']['unit'],
                                         'scale': manifest['moment_residual']['scale'],
                                         'tolerance': float(manifest['moment_residual']['abs_tolerance']),
                                         'reference_point_global': [float(v) for v in origin]}
    if force_residual is not None and force_residual > float(manifest['force_residual']['abs_tolerance']):
        failures.append('anchor force residual %.3e exceeds gate' % force_residual)
    if moment_residual is not None and moment_residual > float(manifest['moment_residual']['abs_tolerance']):
        failures.append('anchor moment residual %.3e exceeds gate' % moment_residual)
    anchor_tol = float(manifest['anchor_displacement']['abs_tolerance'])
    prescribed_tol = (float(prescribed_tolerance_m)
                      if prescribed_tolerance_m is not None else anchor_tol)
    fixed_max = max(anchor_displacements.values()) if anchor_displacements else None
    prescribed_max = (max(value['error_m'] for value in prescribed_checks.values())
                      if prescribed_checks else None)
    prescribed_perp_max = (max(value['perpendicular_m'] for value in prescribed_checks.values())
                           if prescribed_checks else None)
    details['anchor_displacement'] = {'values_m': anchor_displacements,
                                      'max_m': fixed_max,
                                      'tolerance_m': anchor_tol,
                                      'scope': 'fixed anchors only',
                                      'coordinate_sources': anchor_coordinate_sources,
                                      'unit': manifest['anchor_displacement']['unit']}
    details['prescribed_displacement'] = {
        'checks': prescribed_checks,
        'max_error_m': prescribed_max,
        'max_perpendicular_m': prescribed_perp_max,
        'tolerance_m': prescribed_tol,
        'scope': 'moving anchors compared with the prescribed local-axis total; not zero-U',
        'unit': manifest['anchor_displacement']['unit'],
    }
    if fixed_max is not None and fixed_max > anchor_tol:
        failures.append('fixed anchor displacement %.3e exceeds gate %.3e'
                        % (fixed_max, anchor_tol))
    if prescribed_max is not None and prescribed_max > prescribed_tol:
        failures.append('prescribed anchor total error %.3e exceeds gate %.3e'
                        % (prescribed_max, prescribed_tol))
    if prescribed_perp_max is not None and prescribed_perp_max > prescribed_tol:
        failures.append('prescribed anchor perpendicular drift %.3e exceeds gate %.3e'
                        % (prescribed_perp_max, prescribed_tol))

    cable_instances = []
    for target, detail in anchor_sets.items():
        for instance, _ in detail['nodes']:
            if instance not in cable_instances:
                cable_instances.append(instance)
    cable = {'instances': {}, 'required_instances': cable_instances}
    cable_missing = []
    strain_missing = []
    min_axial = None
    min_strain = None
    for instance in cable_instances:
        area, area_source = _cable_area_for_instance(contract, deck, instance)
        labels, s_values = _element_field(z, step, instance, 'S')
        if s_values is None or not _finite(s_values) or area is None:
            cable_missing.append('%s S/area' % instance)
            cable['instances'][instance] = {'available': False,
                                            'reason': 'S missing/non-finite or area unresolved',
                                            'area_source': area_source}
            continue
        s11 = s_values[:, 0]
        axial = s11 * area
        entry = {'available': True, 'area_m2': area, 'area_source': area_source,
                 'min_s11_Pa': float(np.min(s11)), 'max_s11_Pa': float(np.max(s11)),
                 'min_axial_N': float(np.min(axial)), 'max_axial_N': float(np.max(axial)),
                 'values': int(len(s11))}
        local_min = float(np.min(axial))
        min_axial = local_min if min_axial is None else min(min_axial, local_min)
        elabels, e_values = _element_field(z, step, instance, 'E')
        if e_values is None or not _finite(e_values):
            strain_missing.append('%s E' % instance)
            entry['strain_available'] = False
        else:
            e11 = e_values[:, 0]
            entry['min_e11'] = float(np.min(e11))
            entry['max_e11'] = float(np.max(e11))
            entry['strain_available'] = True
            local_strain = float(np.min(e11))
            min_strain = local_strain if min_strain is None else min(min_strain, local_strain)
        cable['instances'][instance] = entry
    cable_complete = not cable_missing
    coverage['cable_S'] = {'required': len(cable_instances), 'complete': cable_complete,
                           'missing': cable_missing}
    coverage['cable_E'] = {'required': len(cable_instances),
                           'available': not strain_missing,
                           'missing': strain_missing,
                           'policy': 'diagnostic only; slack/compression gate uses axial force'}
    cable['min_axial_N'] = min_axial
    cable['min_strain'] = min_strain
    cable['compression_tolerance_N'] = float(manifest['cable_axial']['compression_tolerance_N'])
    cable['tension_margin_N'] = float(manifest['cable_axial']['tension_margin_N'])
    cable['slack_strain_threshold'] = manifest['cable_axial'].get('slack_strain_threshold')
    cable['strain_policy'] = ('E11 is diagnostic; a negative relative strain does not prove '
                              'slack when initial stress leaves positive axial force')
    details['cable_axial'] = cable
    if not cable_complete:
        unavailable.append('cable S/area coverage incomplete: %s' % cable_missing[:5])
    if min_axial is not None:
        if min_axial < -float(manifest['cable_axial']['compression_tolerance_N']):
            failures.append('cable compression %.3e N exceeds gate' % min_axial)
        if min_axial < float(manifest['cable_axial']['tension_margin_N']):
            failures.append('cable axial force %.3e N is below the tension margin %.3e N'
                            % (min_axial, float(manifest['cable_axial']['tension_margin_N'])))

    edge_set = set(int(value) for value in contract['removal']['nodes'])
    edge_labels, edge_u = _instance_field(z, step, membrane_instance, 'U')
    edge_missing = []
    edge_complete = True
    if edge_u is None or not _finite(edge_u):
        edge_complete = False
        edge_missing.append('membrane U missing/non-finite')
    else:
        order = {int(label): index for index, label in enumerate(edge_labels)}
        missing = sorted(edge_set - set(order))
        if missing:
            edge_complete = False
            edge_missing.extend(str(label) for label in missing[:20])
        else:
            rows = np.asarray([edge_u[order[label]] for label in sorted(edge_set)], dtype=float)
            if not _finite(rows):
                edge_complete = False
                edge_missing.append('non-finite edge U values')
            else:
                edge_magnitude = float(np.max(np.linalg.norm(rows, axis=1)))
                edge_u3 = float(np.max(np.abs(rows[:, 2])))
                details['edge_displacement'] = {
                    'mode': manifest['edge_displacement']['mode'],
                    'max_magnitude_m': edge_magnitude, 'max_u3_m': edge_u3,
                    'label_count': len(rows), 'missing': [],
                    'note': 'measured free-edge response; the deck has no direct edge U3 restraint',
                }
                if manifest['edge_displacement']['mode'] == 'gate':
                    if edge_magnitude > float(manifest['edge_displacement']['abs_max_m']):
                        failures.append('free-edge displacement exceeds gate')
    coverage['edge'] = {'required': len(edge_set), 'complete': edge_complete,
                        'missing': edge_missing}
    if not edge_complete:
        unavailable.append('free-edge coverage incomplete: %s' % edge_missing[:5])

    metadata = load_json(metadata_path)
    energy = _energy_gate(metadata, step, manifest['energy_ratio'])
    details['energy_ratio'] = energy
    if energy.get('gate_status') == 'unavailable':
        unavailable.append('energy step/region missing: %s/%s'
                           % (step, manifest['energy_ratio']['region']))
    elif energy.get('gate_status') != 'ok':
        failures.append('energy gate %s: %s' % (energy.get('gate_status'),
                                                energy.get('reason', '')))
    elif energy['selected_ratio'] > float(manifest['energy_ratio']['max_ratio']):
        failures.append('energy ratio %.3e exceeds gate' % energy['selected_ratio'])

    vf_available = False
    vf_max = None
    for instance in cable_instances:
        labels, vf = _instance_field(z, step, instance, 'VF')
        if vf is None or not _finite(vf):
            continue
        vf_available = True
        local = float(np.max(np.linalg.norm(vf.reshape(len(vf), -1), axis=1)))
        vf_max = local if vf_max is None else max(vf_max, local)
    details['vf'] = {'available': vf_available, 'max_magnitude': vf_max,
                     'mode': manifest.get('vf', {}).get('mode', 'record_only')}
    if manifest.get('vf', {}).get('mode') == 'gate' and not vf_available:
        unavailable.append('VF required but unavailable')

    if failures:
        status = 'fail'
    elif (not anchor_complete or not cable_complete or not edge_complete
          or energy.get('gate_status') != 'ok' or not applied_complete
          or (manifest.get('vf', {}).get('mode') == 'gate' and not vf_available)):
        status = 'unavailable'
    else:
        status = 'pass'
    return {'status': status, 'mechanical_screen_passed': status == 'pass',
            'failures': failures, 'unavailable': unavailable,
            'coverage': coverage, 'gates': details}


# ---- geometry rebuild ----------------------------------------------------
def build_geometry(base_geometry: Path, reference_deck: Path, state: Path,
                   step: str, out: Path, membrane_instance: str = 'MEMBRANE-1') -> dict:
    deck = sc.parse_deck(reference_deck)
    ref = deck.parts[deck.instances[membrane_instance]['part']]['nodes']
    z = np.load(base_geometry)
    base_labels = np.asarray(z['node_labels'], dtype=np.int64)
    st = np.load(state)
    labels_key = 'labels__%s' % membrane_instance
    u_key = 'terminal__%s__%s__U' % (step, membrane_instance)
    if labels_key not in st.files or u_key not in st.files:
        raise DriverError('state lacks %s/%s' % (labels_key, u_key))
    state_labels = np.asarray(st[labels_key], dtype=np.int64)
    if set(int(v) for v in state_labels) != set(int(v) for v in base_labels):
        raise DriverError('state and geometry label sets differ')
    order = {int(label): index for index, label in enumerate(state_labels)}
    u = np.asarray(st[u_key], dtype=np.float64)
    coords = np.asarray(z['node_xyz_m'], dtype=np.float64).copy()
    for row, label in enumerate(base_labels):
        coords[row] = np.asarray(ref[int(label)]) + u[order[int(label)]]
    payload = {key: z[key] for key in z.files}
    payload['node_xyz_m'] = coords
    np.savez_compressed(out, **payload)
    return {'labels': int(base_labels.size), 'step': step,
            'max_change_m': float(np.linalg.norm(u, axis=1).max())}


# ---- runner abstraction --------------------------------------------------
class SshRunner:
    """Thin real runner; portable tests use a fake with the same methods."""

    def __init__(self, outdir: Path, contract_path: Path, remote_root: str,
                 host: str, remote_temp: str):
        self.outdir = Path(outdir)
        self.contract_path = Path(contract_path)
        self.remote_root = remote_root
        self.host = host
        self.remote_temp = remote_temp.rstrip('/\\')
        self.ssh_base = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=15', host]

    def _remote(self, job: str, name: str = None) -> str:
        return self.remote_temp + '/' + self.remote_root

    def _sh(self, command, timeout=1800, check=True):
        result = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
        if check and result.returncode != 0:
            raise DriverError('command failed (%d): %s\n%s\n%s'
                              % (result.returncode, command, result.stdout[-2000:],
                                 result.stderr[-2000:]))
        return result

    def native_dir(self, job: str) -> Path:
        return self.outdir / 'native' / job

    def submit(self, deck: Path, job: str, extractor: Path) -> Path:
        local = self.native_dir(job)
        local.mkdir(parents=True, exist_ok=True)
        bat = local / ('run_%s.bat' % job)
        bat.write_text('@echo off\r\ncd /d %%~dp0\r\n'
                       '"C:\\Program Files\\SIMULIA\\Commands\\abaqus.bat" '
                       'analysis job=%s input=%s cpus=4 interactive '
                       'output_precision=full\r\n' % (job, deck.name),
                       encoding='utf-8', newline='\r\n')
        remote = self._remote(job)
        self._sh(self.ssh_base + ['cmd /c if not exist "%s" mkdir "%s"' % (remote, remote)])
        self._sh(['scp', str(deck), str(bat), str(extractor), str(self.contract_path),
                  '%s:%s/' % (self.host, remote)])
        self._sh(self.ssh_base + ['cmd /c ' + remote + '\\run_%s.bat' % job], timeout=1800,
                 check=False)
        for suffix in ('.sta', '.msg', '.dat'):
            self._sh(['scp', '%s:%s/%s%s' % (self.host, remote, job, suffix), str(local)],
                     check=False)
        self._sh(['scp', '%s:%s/%s.odb' % (self.host, remote, job), str(local)], check=False)
        return local

    def extract(self, job: str, deck: Path, step: str) -> tuple:
        local = self.native_dir(job)
        remote = self._remote(job)
        read_bat = local / ('read_%s.bat' % job)
        read_bat.write_text('@echo off\r\ncd /d %%~dp0\r\n'
                            '"C:\\Program Files\\SIMULIA\\Commands\\abaqus.bat" '
                            'python export_fixed_anchor_state.py %s.odb %s-state.npz '
                            '%s-state.json %s\r\n'
                            % (job, job, job, self.contract_path.name),
                            encoding='utf-8', newline='\r\n')
        self._sh(['scp', str(read_bat), '%s:%s/' % (self.host, remote)])
        self._sh(self.ssh_base + ['cmd /c ' + remote + '\\read_%s.bat' % job], timeout=900)
        npz = local / ('%s-state.npz' % job)
        meta = local / ('%s-state.json' % job)
        self._sh(['scp', '%s:%s/%s-state.npz' % (self.host, remote, job), str(npz)])
        self._sh(['scp', '%s:%s/%s-state.json' % (self.host, remote, job), str(meta)])
        return npz, meta


# ---- driver --------------------------------------------------------------
def _geometry_labels(path: Path) -> np.ndarray:
    return np.asarray(np.load(path)['node_labels'], dtype=np.int64)


def _trial_record_path(outdir: Path, trial: int) -> Path:
    return outdir / ('t%d-receipt.json' % trial)


def _trial_state_path(outdir: Path, trial: int) -> Path:
    return outdir / ('t%d-state.npz' % trial)


def _previous_state(outdir: Path, trial: int, hold_state: Path, hold_receipt: Path,
                    config: dict, contract: dict, derivation: dict,
                    hold_labels) -> tuple:
    if trial <= 1:
        state = load_state(hold_state, hold_receipt, config, contract, derivation,
                           'Step-GlobalTension', expected_labels=hold_labels)
        return state['labels'], state['u'], 'hold'
    path = _trial_state_path(outdir, trial - 1)
    receipt = _trial_record_path(outdir, trial - 1)
    loaded = load_state(path, receipt, config, contract, derivation, 'Step-SRP',
                        expected_labels=hold_labels)
    return loaded['labels'], loaded['u'], 'trial-%d' % (trial - 1)


def _records(outdir: Path) -> dict:
    path = outdir / 'trials.json'
    return load_json(path) if path.exists() else {}


def _write_records(outdir: Path, records: dict) -> None:
    write_json(outdir / 'trials.json', records)


def _validate_config(config: dict, require_factor: bool = True) -> None:
    required = ('model_id', 'case', 'problem', 'parent', 'parent_contract', 'derivation',
                'base_geometry', 'ray', 'outdir', 'job_prefix', 'remote_dir',
                'global_submission_cap', 'case_submission_cap', 'max_trials',
                'convergence', 'mechanical_screen', 'optical_stability')
    missing = [key for key in required if key not in config]
    if missing:
        raise DriverError('config lacks required keys: %s' % missing)
    if config.get('support_model') != sc.SUPPORT_MODEL:
        raise DriverError('config support_model is not %s' % sc.SUPPORT_MODEL)
    if require_factor:
        factor = config.get('factor')
        if not isinstance(factor, (int, float)) or not math.isfinite(float(factor)) or factor <= 0:
            raise DriverError('config factor must be a positive native-derived number')
    convergence = config['convergence']
    for key in ('r_load_max', 'shape_relative_max'):
        if key not in convergence or float(convergence[key]) <= 0:
            raise DriverError('convergence.%s must be positive' % key)
    if int(config['max_trials']) <= 0:
        raise DriverError('max_trials must be positive')


def run_srp(config_path: Path, trials_limit=None, start_at=None, runner=None,
            dry_run=False) -> dict:
    config_path = Path(config_path)
    config = load_json(config_path)
    _validate_config(config, require_factor=True)
    outdir = Path(config['outdir'])
    outdir.mkdir(parents=True, exist_ok=True)
    contract = load_json(Path(config['parent_contract']))
    derivation = load_json(Path(config['derivation']))
    if contract.get('support_model') != sc.SUPPORT_MODEL:
        raise DriverError('contract support model mismatch')
    if derivation.get('support_model') != sc.SUPPORT_MODEL:
        raise DriverError('derivation support model mismatch')
    if config.get('optical_stability', {}).get('mode') != 'report_only':
        raise DriverError('optical_stability.mode must be report_only')
    if config.get('optical_stability', {}).get('required_for_coupling_convergence') is not False:
        raise DriverError('optical stability must not gate coupling convergence')
    try:
        validate_mechanical_preflight(config.get('mechanical_screen', {}))
        mechanical_available = True
    except PreflightError:
        mechanical_available = False
    for key in ('hold_state', 'hold_receipt'):
        if key not in config:
            raise DriverError('SRP config lacks %s' % key)

    ledger = SubmissionLedger(outdir / 'submission-ledger.json',
                              config['global_submission_cap'], config['case_submission_cap'])
    ledger.check()
    if not mechanical_available and not dry_run:
        return _finish_status(outdir, {}, ledger, 'preflight-rejected', 0,
                              extra={'error': 'mechanical preflight lacks approved numeric gates'})
    hold_labels = _geometry_labels(config['base_geometry'])
    hold = load_state(config['hold_state'], config['hold_receipt'], config, contract,
                      derivation, 'Step-GlobalTension', expected_labels=hold_labels)
    hold_u3 = _align_u3(hold['labels'], hold['u'], hold_labels)
    records = _records(outdir)
    previous_pass = False
    start = 1
    if start_at is not None:
        if start_at < 1:
            raise DriverError('--start must be >= 1')
        start = start_at
    # Resume: only receipts are trusted.
    for trial in range(1, config['max_trials'] + 1):
        state_path = _trial_state_path(outdir, trial)
        receipt_path = _trial_record_path(outdir, trial)
        if state_path.exists() or receipt_path.exists():
            loaded = load_state(state_path, receipt_path, config, contract, derivation,
                                'Step-SRP', expected_labels=hold_labels)
            previous_pass = bool(records.get(str(trial), {}).get('load_shape_pass'))
            start = max(start, trial + 1)
            continue
        start = max(start, trial)
        break
    else:
        return {'status': 'already-complete', 'termination_reason': 'all-trials-present',
                'records': records, 'budget': ledger.summary()}

    executed = 0
    for trial in range(start, config['max_trials'] + 1):
        if trials_limit is not None and executed >= trials_limit:
            return _finish_status(outdir, records, ledger,
                                  'chunk-ended', trial - 1)
        prev_labels, prev_u, prev_source = _previous_state(
            outdir, trial, Path(config['hold_state']), Path(config['hold_receipt']),
            config, contract, derivation, hold_labels)
        if trial == 1:
            geometry = outdir / 'geometry-t0.npz'
            if not geometry.exists():
                build_geometry(config['base_geometry'], config['parent'], config['hold_state'],
                               'Step-GlobalTension', geometry,
                               contract['membrane']['instance'])
            stage = 'deformed'
        else:
            geometry = outdir / ('geometry-t%d.npz' % (trial - 1))
            if not geometry.exists():
                build_geometry(config['base_geometry'], config['parent'],
                               _trial_state_path(outdir, trial - 1), 'Step-SRP', geometry,
                               contract['membrane']['instance'])
            stage = 'deformed'
        deck = outdir / ('t%d.inp' % trial)
        prepare_ledger = outdir / ('t%d-prepare.json' % trial)
        prep.prepare(Path(config['parent']), geometry, deck, config['ray'], config['factor'],
                     config['problem'], prepare_ledger,
                     Path(config['parent_contract']), Path(config['derivation']),
                     geometry_stage=stage)
        if dry_run:
            return _finish_status(outdir, records, ledger, 'dry-run', trial - 1,
                                  extra={'prepared_deck': str(deck),
                                         'prepared_ledger': str(prepare_ledger),
                                         'mechanical_preflight_approved': mechanical_available})
        job = '%s_T%d' % (config['job_prefix'], trial)
        try:
            ledger.begin(job, 'srp')
        except BudgetExhausted as exc:
            return _finish_status(outdir, records, ledger, 'budget-exhausted', trial - 1,
                                  extra={'budget_error': str(exc)})
        if runner is None:
            raise DriverError('native runner is required for --mode srp')
        try:
            native = runner.submit(deck, job, Path(__file__).parent / 'export_fixed_anchor_state.py')
            receipt = verify_native_receipt(native, job)
        except Exception as exc:
            ledger.finish(job, 'failed', {'error': str(exc)})
            return _finish_status(outdir, records, ledger, 'native-failure', trial,
                                  extra={'error': str(exc)})
        if not receipt['valid']:
            ledger.finish(job, 'native-failure', receipt)
            return _finish_status(outdir, records, ledger, 'native-failure', trial,
                                  extra={'receipt': receipt})
        state_path = _trial_state_path(outdir, trial)
        try:
            npz, meta = runner.extract(job, deck, 'Step-SRP')
            shutil.copyfile(npz, state_path)
        except Exception as exc:
            ledger.finish(job, 'extraction-failure', {'error': str(exc)})
            return _finish_status(outdir, records, ledger, 'native-failure', trial,
                                  extra={'error': str(exc)})
        z = np.load(state_path)
        label_key = 'labels__%s' % contract['membrane']['instance']
        u_key = 'terminal__Step-SRP__%s__U' % contract['membrane']['instance']
        if label_key not in z.files or u_key not in z.files:
            ledger.finish(job, 'state-incomplete', {})
            return _finish_status(outdir, records, ledger, 'native-failure', trial,
                                  extra={'error': 'state lacks labels/U'})
        state_labels = np.asarray(z[label_key], dtype=np.int64)
        state_u = np.asarray(z[u_key], dtype=np.float64)
        state_export_valid = (state_labels.ndim == 1
                              and len(state_labels) == len(set(int(v) for v in state_labels))
                              and state_u.shape == (len(state_labels), 3)
                              and bool(np.all(np.isfinite(state_u))))
        if not state_export_valid:
            ledger.finish(job, 'state-incomplete', {})
            return _finish_status(outdir, records, ledger, 'native-failure', trial,
                                  extra={'error': 'state labels/U are invalid or non-finite'})
        load_result = compute_r_load(geometry, deck, config['ray'])
        u3_current = _align_u3(state_labels, state_u, hold_labels)
        u3_previous = _align_u3(prev_labels, prev_u, hold_labels)
        shape = shape_metrics(u3_current, u3_previous, hold_u3,
                              threshold=config['convergence']['shape_relative_max'],
                              resolution_m=config['convergence'].get(
                                  'shape_resolution_m', DEFAULT_SHAPE_RESOLUTION_M))
        prepare_payload = load_json(prepare_ledger)
        screen = mechanical_screen(state_path, meta, contract, config, 'Step-SRP',
                                   sc.parse_deck(deck),
                                   applied_force=prepare_payload['loads']['resultant_force_N'],
                                   applied_moment=prepare_payload['loads']['resultant_moment_Nm'])
        eligible = bool(screen['mechanical_screen_passed'])
        state_receipt = {
            'schema': STATE_RECEIPT_SCHEMA, 'support_model': sc.SUPPORT_MODEL,
            'model_id': config['model_id'], 'case': config['case'],
            'trial': trial, 'parent_sha256': derivation['output']['sha256'],
            'input_sha256': sha256_file(deck), 'state_sha256': sha256_file(state_path),
            'labels_sha256': _labels_digest(state_labels), 'step': 'Step-SRP',
            'ray': config['ray'], 'native': receipt,
            'native_completed': True, 'state_export_valid': True,
            'mechanical_screen_passed': eligible,
            'eligible_for_followup': eligible, 'success': True,
        }
        write_json(_trial_record_path(outdir, trial), state_receipt)
        record = {
            'trial': trial, 'job': job, 'native_receipt': receipt,
            'r_load': load_result['r_load'], 'r_load_status': load_result['status'],
            'shape': shape, 'previous_state': prev_source,
            'applied_srp_force_N': prepare_payload['loads']['resultant_force_N'],
            'applied_srp_moment_Nm': prepare_payload['loads']['resultant_moment_Nm'],
            'mechanical_screen': screen,
            'eligible_for_followup': eligible,
            'optical_stability': {'mode': 'report_only',
                                  'required_for_coupling_convergence': False,
                                  'status': 'not_requested'},
        }
        evaluate_trial(record, previous_pass,
                       config['convergence']['r_load_max'],
                       config['convergence']['shape_relative_max'])
        records[str(trial)] = record
        _write_records(outdir, records)
        ledger.finish(job, 'completed', receipt)
        previous_pass = record['load_shape_pass']
        executed += 1
        if screen['status'] != 'pass':
            return _finish_status(outdir, records, ledger,
                                  'mechanical-screen-%s' % screen['status'], trial,
                                  extra={'mechanical_screen_passed': False,
                                         'mechanical_screen': screen})
        if record['coupling_converged']:
            return _finish_status(outdir, records, ledger, 'criterion-met', trial,
                                  extra={'mechanical_screen_passed': screen['mechanical_screen_passed']})
    return _finish_status(outdir, records, ledger, 'budget-exhausted',
                          max(int(key) for key in records) if records else 0)


def run_preload(config_path: Path, runner=None, dry_run=False) -> dict:
    config = load_json(config_path)
    _validate_config(config, require_factor=False)
    outdir = Path(config['outdir'])
    outdir.mkdir(parents=True, exist_ok=True)
    contract = load_json(Path(config['parent_contract']))
    derivation = load_json(Path(config['derivation']))
    try:
        prep.validate_parent(Path(config['parent']), contract, derivation)
    except Exception as exc:
        return {'status': 'parent-rejected', 'termination_reason': 'preload',
                'error': str(exc)}
    ledger = SubmissionLedger(outdir / 'submission-ledger.json',
                              config['global_submission_cap'], config['case_submission_cap'])
    ledger.check()
    try:
        validate_mechanical_preflight(config.get('mechanical_screen', {}))
    except PreflightError as exc:
        return {'status': 'preflight-rejected', 'termination_reason': 'mechanical-preflight',
                'error': str(exc)}
    if dry_run:
        return {'status': 'dry-run', 'termination_reason': 'preload', 'budget': ledger.summary()}
    if runner is None:
        raise DriverError('native runner is required for preload mode')
    job = '%s_PRELOAD' % config['job_prefix']
    deck = Path(config['parent'])
    try:
        ledger.begin(job, 'preload')
    except BudgetExhausted as exc:
        return {'status': 'budget-exhausted', 'termination_reason': 'preload', 'error': str(exc)}
    try:
        native = runner.submit(deck, job, Path(__file__).parent / 'export_fixed_anchor_state.py')
        receipt = verify_native_receipt(native, job)
        if not receipt['valid']:
            ledger.finish(job, 'native-failure', receipt)
            return {'status': 'native-failure', 'termination_reason': 'preload',
                    'receipt': receipt}
        npz, meta = runner.extract(job, deck, 'Step-GlobalTension')
        state_path = outdir / 'preload-state.npz'
        shutil.copyfile(npz, state_path)
        z = np.load(state_path)
        labels_key = 'labels__%s' % contract['membrane']['instance']
        u_key = 'terminal__Step-GlobalTension__%s__U' % contract['membrane']['instance']
        if labels_key not in z.files or u_key not in z.files:
            ledger.finish(job, 'state-incomplete', {})
            return {'status': 'native-failure', 'termination_reason': 'preload',
                    'error': 'state lacks labels/U'}
        labels = np.asarray(z[labels_key], dtype=np.int64)
        u = np.asarray(z[u_key], dtype=np.float64)
        state_export_valid = (labels.ndim == 1
                              and len(labels) == len(set(int(v) for v in labels))
                              and u.shape == (len(labels), 3)
                              and bool(np.all(np.isfinite(u))))
        if not state_export_valid:
            ledger.finish(job, 'state-incomplete', {})
            return {'status': 'native-failure', 'termination_reason': 'preload',
                    'error': 'state labels/U are invalid or non-finite'}
        screen = mechanical_screen(state_path, meta, contract, config, 'Step-GlobalTension',
                                   sc.parse_deck(deck))
        mechanical_passed = bool(screen['mechanical_screen_passed'])
        eligible = bool(state_export_valid and mechanical_passed)
        state_receipt = {
            'schema': STATE_RECEIPT_SCHEMA, 'support_model': sc.SUPPORT_MODEL,
            'model_id': config['model_id'], 'case': config['case'], 'trial': 0,
            'parent_sha256': derivation['output']['sha256'],
            'input_sha256': sha256_file(deck), 'state_sha256': sha256_file(state_path),
            'labels_sha256': _labels_digest(labels), 'step': 'Step-GlobalTension',
            'ray': config['ray'], 'native': receipt,
            'native_completed': True, 'state_export_valid': True,
            'mechanical_screen_passed': mechanical_passed,
            'eligible_for_followup': eligible, 'success': True,
            'damping_factor_observed': parse_damping_factor(
                (Path(native) / (job + '.sta')).read_text(encoding='utf-8', errors='replace')
                if (Path(native) / (job + '.sta')).exists() else ''),
        }
        write_json(outdir / 'preload-receipt.json', state_receipt)
        status = ('completed' if eligible
                  else ('mechanical-screen-%s' % screen['status']))
        ledger.finish(job, status, receipt)
        payload = {'status': status, 'termination_reason': 'preload',
                   'state': str(state_path), 'receipt': state_receipt,
                   'native_completed': True, 'state_export_valid': True,
                   'mechanical_screen_passed': mechanical_passed,
                   'eligible_for_followup': eligible,
                   'mechanical_screen': screen}
        write_json(outdir / 'preload-status.json', payload)
        return payload
    except Exception as exc:
        ledger.finish(job, 'failed', {'error': str(exc)})
        return {'status': 'native-failure', 'termination_reason': 'preload',
                'error': str(exc)}


def _finish_status(outdir: Path, records: dict, ledger: SubmissionLedger,
                   reason: str, trials_used: int, extra=None) -> dict:
    payload = {'status': reason, 'termination_reason': reason,
               'trials_used': trials_used, 'records': records,
               'budget': ledger.summary()}
    if extra:
        payload.update(extra)
    write_json(outdir / 'status.json', payload)
    return payload


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--mode', choices=('srp', 'preload'), default='srp')
    parser.add_argument('--trials', type=int)
    parser.add_argument('--start', type=int)
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--runner', choices=('ssh', 'none'), default='ssh')
    parser.add_argument('--ssh-host',
                        default=os.environ.get('FIXED_ANCHOR_SSH_HOST'))
    parser.add_argument('--remote-temp',
                        default=os.environ.get('FIXED_ANCHOR_REMOTE_TEMP'))
    args = parser.parse_args(argv)
    config = load_json(args.config)
    runner = None
    if args.runner == 'ssh' and not args.dry_run:
        if not args.ssh_host:
            parser.error('--ssh-host or FIXED_ANCHOR_SSH_HOST is required for SSH runs')
        if not args.remote_temp:
            parser.error('--remote-temp or FIXED_ANCHOR_REMOTE_TEMP is required for SSH runs')
        runner = SshRunner(Path(config['outdir']), Path(config['parent_contract']),
                           config['remote_dir'], args.ssh_host, args.remote_temp)
    if args.mode == 'preload':
        result = run_preload(args.config, runner=runner, dry_run=args.dry_run)
    else:
        result = run_srp(args.config, trials_limit=args.trials, start_at=args.start,
                         runner=runner, dry_run=args.dry_run)
    print(json.dumps({key: result[key] for key in result
                      if key not in ('records', 'receipt')}, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
