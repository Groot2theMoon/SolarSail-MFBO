"""Run one approved ACT stage with explicit lineage and submission budget.

This is a preparation-first driver.  ``dry_run=True`` prepares and validates a
deck without submitting.  A native submission additionally requires an
explicit ``approved=True`` argument; the frozen contract itself keeps
``native_submission_approved=false``.

The driver never treats an exported U/COORD NPZ as a complete restart state.
The only state hand-off implemented here is a validated full-history replay:
each branch is prepared from the frozen parent deck and the extracted parent
state, and the branch parent is checked by digest and label set.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
from pathlib import Path
from typing import Callable, Optional

import numpy as np

import cable_actuation_contract as cac
import fixed_surface_traction as fst
import prepare_cable_actuation_case as prep
import run_fixed_anchor_problem as rfp
import support_contract as sc

STATE_RECEIPT_SCHEMA = 'cable-actuation-state-receipt/v1'
LEDGER_SCHEMA = 'cable-actuation-submission-ledger/v1'
PILOT_SCHEMA = 'cable-actuation-pilot/v1'
BUDGET_KEYS = {'ACT-P': 'act_p', 'ACT-N': 'act_n', 'ACT-H': 'act_h',
               'ACT-D': 'act_d', 'ACT-C': 'act_c'}


class PilotError(RuntimeError):
    pass


class PreflightError(PilotError):
    pass


class BudgetExhausted(PilotError):
    pass


class ActiveJobError(PilotError):
    pass


class StateReceiptError(PilotError):
    pass


def _utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def _load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _write_json(path: Path, payload) -> None:
    sc.write_json(path, payload)


def _labels_digest(labels) -> str:
    array = np.asarray(labels, dtype=np.int64)
    return hashlib.sha256(array.tobytes()).hexdigest()


def _stage_step(contract: dict, stage_id: str) -> str:
    for stage in contract['stages']:
        if stage['id'] == stage_id:
            return stage['step_name']
    raise PilotError('unknown stage %r' % stage_id)


def _stage_parent(contract: dict, stage_id: str) -> Optional[str]:
    for stage in contract['stages']:
        if stage['id'] == stage_id:
            return stage['parent']
    raise PilotError('unknown stage %r' % stage_id)


class PilotLedger:
    """Per-stage caps with a single active job, persisted atomically."""

    def __init__(self, path: Path, budget: dict):
        self.path = Path(path)
        self.budget = {key: int(budget[key]) for key in
                       ('act_p', 'act_n', 'act_h', 'act_d', 'act_c')}
        self.global_cap = int(budget['total'])
        if self.path.exists():
            self.payload = _load_json(self.path)
            if self.payload.get('schema') != LEDGER_SCHEMA:
                raise PilotError('unexpected submission-ledger schema')
            if self.payload.get('budget') != self.budget:
                raise PilotError('submission-ledger budget differs from contract')
        else:
            self.payload = {
                'schema': LEDGER_SCHEMA,
                'budget': self.budget,
                'global_used': 0,
                'stage_used': {key: 0 for key in self.budget},
                'active': None,
                'submissions': [],
            }

    def _save(self) -> None:
        _write_json(self.path, self.payload)

    def check(self, stage_id: str) -> None:
        if self.payload.get('active'):
            raise ActiveJobError('an active submission exists: %r'
                                 % self.payload['active'])
        if int(self.payload['global_used']) >= self.global_cap:
            raise BudgetExhausted('global submission cap %d is exhausted' % self.global_cap)
        key = BUDGET_KEYS[stage_id]
        if int(self.payload['stage_used'].get(key, 0)) >= self.budget[key]:
            raise BudgetExhausted('stage %s cap %d is exhausted'
                                  % (stage_id, self.budget[key]))

    def begin(self, job: str, stage_id: str) -> dict:
        self.check(stage_id)
        key = BUDGET_KEYS[stage_id]
        entry = {'job': job, 'stage': stage_id, 'status': 'started',
                 'started_utc': _utc_now(), 'finished_utc': None, 'receipt': None}
        self.payload['submissions'].append(entry)
        self.payload['global_used'] = int(self.payload['global_used']) + 1
        self.payload['stage_used'][key] = int(self.payload['stage_used'].get(key, 0)) + 1
        self.payload['active'] = {'job': job, 'stage': stage_id,
                                  'started_utc': entry['started_utc']}
        self._save()
        return entry

    def finish(self, job: str, status: str, receipt=None) -> None:
        active = self.payload.get('active')
        if not active or active.get('job') != job:
            raise PilotError('finish without a matching active job %r' % job)
        for entry in reversed(self.payload['submissions']):
            if entry['job'] == job and entry['status'] == 'started':
                entry['status'] = status
                entry['finished_utc'] = _utc_now()
                entry['receipt'] = receipt
                break
        self.payload['active'] = None
        self._save()

    def summary(self) -> dict:
        return {'budget': dict(self.budget), 'global_cap': self.global_cap,
                'global_used': int(self.payload['global_used']),
                'stage_used': dict(self.payload['stage_used']),
                'active': self.payload.get('active')}


def _validate_state_file(path: Path, contract: dict, step: str,
                         expected_labels=None) -> dict:
    path = Path(path)
    if not path.exists():
        raise StateReceiptError('state file does not exist: %s' % path)
    z = np.load(path)
    labels_key = 'labels__%s' % contract['membrane']['instance']
    u_key = 'terminal__%s__%s__U' % (step, contract['membrane']['instance'])
    if labels_key not in z.files or u_key not in z.files:
        raise StateReceiptError('state lacks %s or %s' % (labels_key, u_key))
    labels = np.asarray(z[labels_key], dtype=np.int64)
    u = np.asarray(z[u_key], dtype=np.float64)
    if labels.ndim != 1 or len(labels) != len(set(int(v) for v in labels)):
        raise StateReceiptError('state labels are missing or duplicated')
    if u.shape != (len(labels), 3) or not np.all(np.isfinite(u)):
        raise StateReceiptError('state U has wrong shape or non-finite values')
    if expected_labels is not None:
        if set(int(v) for v in labels) != set(int(v) for v in expected_labels):
            raise StateReceiptError('state labels differ from the reference mesh')
    return {'labels': labels, 'u': u, 'path': path}


def load_state_receipt(receipt_path: Path, contract: dict, stage_id: str,
                       state_path: Optional[Path] = None,
                       require_eligible: bool = False) -> dict:
    receipt_path = Path(receipt_path)
    if not receipt_path.exists():
        raise StateReceiptError('state receipt does not exist: %s' % receipt_path)
    receipt = _load_json(receipt_path)
    if receipt.get('schema') != STATE_RECEIPT_SCHEMA:
        raise StateReceiptError('unexpected state receipt schema')
    if receipt.get('support_model') != cac.SUPPORT_MODEL:
        raise StateReceiptError('state receipt has wrong support model')
    if receipt.get('contract_sha256') != contract['contract_sha256']:
        raise StateReceiptError('state receipt contract digest differs')
    if receipt.get('stage') != stage_id:
        raise StateReceiptError('state receipt stage differs')
    if receipt.get('parent_stage') != _stage_parent(contract, stage_id):
        raise StateReceiptError('state receipt parent stage differs')
    if receipt.get('step') != _stage_step(contract, stage_id):
        raise StateReceiptError('state receipt step differs')
    if contract.get('schema') == cac.SCHEMA_V2:
        if receipt.get('load_model') != contract.get('load_model'):
            raise StateReceiptError('state receipt load_model differs')
    elif list(receipt.get('ray', [])) != [float(value) for value in contract['ray']]:
        raise StateReceiptError('state receipt ray differs')
    if receipt.get('success') is not True:
        raise StateReceiptError('state receipt is not a success')
    if receipt.get('state_export_valid') is not True:
        raise StateReceiptError('state receipt marks the export invalid')
    if require_eligible and receipt.get('eligible_for_followup') is not True:
        raise StateReceiptError('parent state is not eligible for follow-up')
    path = Path(state_path) if state_path is not None else Path(receipt['state_path'])
    if not path.exists():
        raise StateReceiptError('state file does not exist: %s' % path)
    if sc.sha256_file(path) != receipt.get('state_sha256'):
        raise StateReceiptError('state file digest differs from receipt')
    validated = _validate_state_file(path, contract, receipt['step'])
    if _labels_digest(validated['labels']) != receipt.get('labels_sha256'):
        raise StateReceiptError('state label digest differs from receipt')
    validated['receipt'] = receipt
    return validated


def _base_geometry(contract: dict, geometry: Optional[Path]) -> Path:
    if geometry is not None:
        return Path(geometry)
    base = contract.get('base_geometry')
    if base and base.get('path'):
        return Path(base['path'])
    raise PilotError('a base geometry NPZ is required for SRP stages')


def build_current_geometry(base_geometry: Path, state_path: Path, contract: dict,
                           step: str, out: Path) -> dict:
    """Build the deformed membrane NPZ from the base mesh and extracted state.

    COORD is preferred when present because it is the exported current
    coordinate; otherwise U is added to the frozen reference coordinates.
    Neither path claims that the NPZ is a complete restart state.
    """
    base = np.load(Path(base_geometry))
    state = np.load(Path(state_path))
    instance = contract['membrane']['instance']
    labels_key = 'labels__%s' % instance
    if labels_key not in state.files:
        raise PilotError('state lacks %s' % labels_key)
    state_labels = np.asarray(state[labels_key], dtype=np.int64)
    base_labels = np.asarray(base['node_labels'], dtype=np.int64)
    if set(int(v) for v in state_labels) != set(int(v) for v in base_labels):
        raise PilotError('state labels differ from base geometry')
    order = {int(label): index for index, label in enumerate(state_labels)}
    base_order = {int(label): index for index, label in enumerate(base_labels)}
    coord_key = 'terminal__%s__%s__COORD' % (step, instance)
    u_key = 'terminal__%s__%s__U' % (step, instance)
    source = None
    if coord_key in state.files:
        coords = np.asarray(state[coord_key], dtype=np.float64)
        if coords.shape != (len(state_labels), 3) or not np.all(np.isfinite(coords)):
            raise PilotError('state COORD has wrong shape or non-finite values')
        rows = [coords[order[int(label)]] for label in base_labels]
        source = 'COORD'
    elif u_key in state.files:
        u = np.asarray(state[u_key], dtype=np.float64)
        if u.shape != (len(state_labels), 3) or not np.all(np.isfinite(u)):
            raise PilotError('state U has wrong shape or non-finite values')
        reference = np.asarray(base['node_xyz_m'], dtype=np.float64)
        rows = [reference[base_order[int(label)]] + u[order[int(label)]]
                for label in base_labels]
        source = 'base+U'
    else:
        raise PilotError('state has neither COORD nor U for %s' % step)
    payload = {key: base[key] for key in base.files}
    payload['node_xyz_m'] = np.asarray(rows, dtype=np.float64)
    out = Path(out)
    np.savez_compressed(out, **payload)
    return {'path': str(out), 'sha256': sc.sha256_file(out),
            'source': source, 'labels': len(base_labels)}


def _check_v2_geometry(geometry_path: Path, contract: dict, deck_path: Path) -> dict:
    identity = prep.validate_reference_geometry(geometry_path, contract, deck_path)
    frozen = contract.get('base_geometry')
    if frozen is not None:
        if identity['sha256'] != frozen.get('sha256'):
            raise PilotError('geometry differs from the frozen base_geometry')
    return identity


def _reference_labels(deck_path: Path, contract: dict) -> np.ndarray:
    deck = sc.parse_deck(Path(deck_path))
    part = deck.parts[contract['membrane']['part']]
    return np.asarray(sorted(int(label) for label in part['nodes']), dtype=np.int64)


def pilot_screening(contract: dict, stage_id: str, deck_path: Path,
                    state_path: Path, metadata_path: Path,
                    prepare_ledger_path: Optional[Path] = None,
                    applied=None) -> dict:
    """Evaluate the full mechanical screen, including moving anchors.

    The fixed-anchor zero-U gate is replaced by a local-axis comparison against
    the stage's prescribed total. For v1 SRP the applied force/moment comes from
    the prepare ledger. For v2 fixed traction it must come from the completed
    state integration; a missing result is unavailable, never zero.
    """
    is_v2 = contract.get('schema') == cac.SCHEMA_V2
    loads = None
    reference_point = [0.0, 0.0, 0.0]
    if is_v2:
        if applied is None:
            return {'status': 'unavailable', 'mechanical_screen_passed': False,
                    'stage': stage_id,
                    'reason': 'current-area traction result unavailable; '
                              'geometry or state fields are missing',
                    'load_model': contract.get('load_model')}
        applied_force = applied.get('force_N')
        applied_moment = applied.get('moment_Nm')
        reference_point = applied.get('reference_point_global')
        if reference_point is None:
            reference_point = contract.get('traction', {}).get(
                'reference_point_global')
        if applied_force is None or applied_moment is None:
            return {'status': 'unavailable', 'mechanical_screen_passed': False,
                    'stage': stage_id,
                    'reason': 'traction result lacks force/moment',
                    'load_model': contract.get('load_model')}
        if (stage_id != 'ACT-P'
                and (applied.get('status') != 'ok'
                     or applied.get('screening_usable') is False)):
            return {'status': 'unavailable', 'mechanical_screen_passed': False,
                    'stage': stage_id,
                    'reason': 'current-area traction quadrature did not meet the frozen '
                              'accuracy gate',
                    'quadrature': applied.get('quadrature'),
                    'load_model': contract.get('load_model')}
    else:
        if prepare_ledger_path is not None and Path(prepare_ledger_path).exists():
            loads = _load_json(Path(prepare_ledger_path)).get('loads')
        applied_force = (loads or {}).get('resultant_force_N') if loads else None
        applied_moment = (loads or {}).get('resultant_moment_Nm') if loads else None
        if loads is None:
            applied_force = [0.0, 0.0, 0.0]
            applied_moment = [0.0, 0.0, 0.0]
    totals = cac.effective_totals(contract, stage_id)
    prescribed = {}
    for end in contract['ends']:
        prescribed['%s/%d' % (end['instance'], end['node_label'])] = {
            'total_m': totals[end['id']],
            'axis': end['local_frame']['x'],
        }
    tolerance = contract['screening']['anchor_displacement'].get('abs_tolerance')
    screening_contract = cac.extraction_contract(contract)
    config = {'mechanical_screen': contract['screening']}
    deck = sc.parse_deck(Path(deck_path))
    result = rfp.mechanical_screen(
        Path(state_path), Path(metadata_path), screening_contract, config,
        _stage_step(contract, stage_id), deck,
        applied_force=applied_force, applied_moment=applied_moment,
        prescribed=prescribed, prescribed_tolerance_m=tolerance,
        reference_point_global=reference_point)
    result['stage'] = stage_id
    result['applied_loads'] = {'force_N': applied_force, 'moment_Nm': applied_moment,
                               'load_model': contract.get('load_model'),
                               'reference_point_global': reference_point,
                               'area_basis': 'current' if is_v2 else 'srp_cload'}
    if is_v2:
        result['traction'] = applied
        result['current_area_m2'] = applied.get('area_current_m2')
    return result


def _check_prepare_ledger(ledger_path: Path, deck_path: Path, contract: dict,
                          stage_id: str, geometry: Optional[Path] = None) -> dict:
    ledger_path = Path(ledger_path)
    deck_path = Path(deck_path)
    if not ledger_path.exists():
        raise PilotError('prepare ledger is missing for an existing deck: %s' % deck_path)
    doc = _load_json(ledger_path)
    if doc.get('schema') != prep.PREPARE_SCHEMA:
        raise PilotError('unexpected prepare-ledger schema')
    if doc.get('contract_sha256') != contract['contract_sha256']:
        raise PilotError('prepare ledger contract digest differs')
    if doc.get('stage') != stage_id:
        raise PilotError('prepare ledger stage differs')
    if doc.get('output', {}).get('sha256') != sc.sha256_file(deck_path):
        raise PilotError('prepare ledger output digest differs from the deck')
    if contract.get('schema') == cac.SCHEMA_V2 and stage_id != 'ACT-P':
        recorded_loads = doc.get('loads') or {}
        if recorded_loads.get('load_model') != contract.get('load_model'):
            raise PilotError('prepare ledger load model differs from the contract')
    if geometry is not None:
        recorded = doc.get('geometry') or {}
        if recorded.get('sha256') != sc.sha256_file(Path(geometry)):
            raise PilotError('prepare ledger geometry digest differs')
    cac.validate_stage_deck(deck_path, contract, stage_id)
    return doc


def _write_receipt(outdir: Path, contract: dict, stage_id: str, deck: Path,
                   state_path: Path, metadata_path: Path, native: dict,
                   parent_receipt: Optional[dict], screening: dict,
                   expected_labels=None, extra: Optional[dict] = None) -> dict:
    state = _validate_state_file(state_path, contract, _stage_step(contract, stage_id),
                                 expected_labels=expected_labels)
    state_ok = True
    passed = screening.get('mechanical_screen_passed') is True
    eligible = bool(state_ok and passed)
    receipt = {
        'schema': STATE_RECEIPT_SCHEMA,
        'support_model': cac.SUPPORT_MODEL,
        'case': contract['case'],
        'contract_sha256': contract['contract_sha256'],
        'stage': stage_id,
        'parent_stage': _stage_parent(contract, stage_id),
        'parent_state_sha256': (parent_receipt.get('state_sha256')
                                if parent_receipt else None),
        'step': _stage_step(contract, stage_id),
        'deck_sha256': sc.sha256_file(deck),
        'state_path': str(state_path),
        'state_sha256': sc.sha256_file(state_path),
        'labels_sha256': _labels_digest(state['labels']),
        'metadata_path': str(metadata_path),
        'native': native,
        'native_completed': True,
        'analysis_completed': True,
        'state_export_valid': state_ok,
        'mechanical_screen_passed': passed,
        'screening_status': screening.get('status', 'unavailable'),
        'eligible_for_followup': eligible,
        'screening': screening,
        'success': True,
        'created_utc': _utc_now(),
    }
    if contract.get('schema') == cac.SCHEMA_V2:
        receipt['load_model'] = contract['load_model']
        receipt['srp_convergence'] = 'not_applicable'
    else:
        receipt['ray'] = list(contract['ray'])
    if extra:
        receipt.update(extra)
    path = outdir / ('%s-receipt.json' % stage_id)
    _write_json(path, receipt)
    return receipt


def _submit_trial(deck_path: Path, job: str, step: str, submitter, runner,
                  extractor, receipt_validator):
    try:
        if submitter is None:
            if runner is None:
                raise PilotError('native runner or submitter is required')
            native = Path(runner.submit(
                deck_path, job,
                Path(__file__).parent / 'export_fixed_anchor_state.py'))
        else:
            native = Path(submitter(deck_path, job))
        validator = receipt_validator or rfp.verify_native_receipt
        native_receipt = validator(native, job)
        if not native_receipt.get('valid'):
            return {'status': 'native-failure', 'native_receipt': native_receipt}, None
        if extractor is not None:
            npz, meta = extractor(job, deck_path, step)
        elif runner is not None:
            npz, meta = runner.extract(job, deck_path, step)
        else:
            raise PilotError('extractor or runner is required')
        return None, {'native': native, 'receipt': native_receipt,
                      'npz': Path(npz), 'meta': Path(meta)}
    except Exception as exc:
        return {'status': 'failed', 'error': str(exc)}, None


def _screening(contract, stage_id, deck_path, state_path, meta_path,
               prepare_ledger_path, screening_fn, applied=None):
    if screening_fn is not None:
        return screening_fn(contract, state_path, meta_path)
    return pilot_screening(contract, stage_id, deck_path, state_path, meta_path,
                           prepare_ledger_path, applied=applied)


def _execute_preload(contract, stage_id, deck_path, prepare_ledger_path, outdir,
                     ledger, submitter, runner, extractor, receipt_validator,
                     screening_fn, parent_doc, applied=None):
    job = '%s_%s' % (contract['case'], stage_id.replace('-', '_'))
    try:
        ledger.begin(job, stage_id)
    except (BudgetExhausted, ActiveJobError) as exc:
        return {'status': 'budget-exhausted' if isinstance(exc, BudgetExhausted)
                else 'active-job', 'stage': stage_id, 'error': str(exc)}
    failure, payload = _submit_trial(deck_path, job,
                                     _stage_step(contract, stage_id),
                                     submitter, runner, extractor, receipt_validator)
    if failure is not None:
        ledger.finish(job, failure['status'], failure.get('native_receipt'))
        return dict(failure, stage=stage_id)
    state_path = outdir / ('%s-state.npz' % stage_id)
    meta_path = outdir / ('%s-state.json' % stage_id)
    state_path.write_bytes(payload['npz'].read_bytes())
    meta_path.write_bytes(payload['meta'].read_bytes())
    try:
        screen = _screening(contract, stage_id, deck_path, state_path, meta_path,
                            prepare_ledger_path, screening_fn, applied=applied)
        receipt = _write_receipt(
            outdir, contract, stage_id, deck_path, state_path, meta_path,
            payload['receipt'], parent_doc, screen,
            expected_labels=_reference_labels(deck_path, contract),
            extra={'trial': 1, 'coupling_converged': True,
                   'convergence_mode': 'preload'})
        status = ('completed' if receipt['eligible_for_followup']
                  else 'mechanical-screen-%s' % screen.get('status', 'unavailable'))
        ledger.finish(job, status, payload['receipt'])
        result = {'status': status, 'stage': stage_id, 'receipt': receipt,
                  'state': str(state_path), 'budget': ledger.summary()}
        _write_json(outdir / ('%s-status.json' % stage_id), result)
        return result
    except Exception as exc:
        ledger.finish(job, 'failed', {'error': str(exc)})
        return {'status': 'failed', 'stage': stage_id, 'error': str(exc)}


def _execute_fixed_traction(contract, stage_id, deck_path, prepare_ledger_path,
                            outdir, ledger, submitter, runner, extractor,
                            receipt_validator, screening_fn, parent_doc,
                            parent_labels, geometry_path):
    step = _stage_step(contract, stage_id)
    job = '%s_%s' % (contract['case'], stage_id.replace('-', '_'))
    try:
        ledger.begin(job, stage_id)
    except (BudgetExhausted, ActiveJobError) as exc:
        return {'status': 'budget-exhausted' if isinstance(exc, BudgetExhausted)
                else 'active-job', 'stage': stage_id, 'error': str(exc)}
    failure, payload = _submit_trial(deck_path, job, step, submitter, runner,
                                     extractor, receipt_validator)
    if failure is not None:
        ledger.finish(job, failure['status'], failure.get('native_receipt'))
        return dict(failure, stage=stage_id)
    state_path = outdir / ('%s-state.npz' % stage_id)
    meta_path = outdir / ('%s-state.json' % stage_id)
    state_path.write_bytes(payload['npz'].read_bytes())
    meta_path.write_bytes(payload['meta'].read_bytes())
    traction = None
    traction_error = None
    applied = None
    try:
        if stage_id == 'ACT-P':
            cac.validate_stage_deck(deck_path, contract, 'ACT-P')
            applied = {'force_N': [0.0, 0.0, 0.0],
                       'moment_Nm': [0.0, 0.0, 0.0],
                       'mode': 'preload_no_load',
                       'load_model': contract['load_model']}
        elif geometry_path is None:
            traction_error = 'geometry is missing; current-area traction is unavailable'
        else:
            try:
                traction = fst.evaluate_state(Path(geometry_path), state_path,
                                              contract, step)
                if (traction.get('state_sha256') != sc.sha256_file(state_path)
                        or traction.get('step') != step):
                    raise fst.TractionError(
                        'traction result does not match the terminal stage state')
                applied = traction
            except Exception as exc:
                traction_error = '%s: %s' % (type(exc).__name__, exc)
        screen = _screening(contract, stage_id, deck_path, state_path, meta_path,
                            prepare_ledger_path, screening_fn, applied=applied)
        expected_labels = (_reference_labels(deck_path, contract)
                           if stage_id == 'ACT-P' else parent_labels)
        receipt = _write_receipt(
            outdir, contract, stage_id, deck_path, state_path, meta_path,
            payload['receipt'], parent_doc, screen,
            expected_labels=expected_labels,
            extra={'load_model': contract['load_model'],
                   'analysis_completed': True,
                   'srp_convergence': 'not_applicable',
                   'traction': traction,
                   'traction_error': traction_error,
                   'current_area_m2': (traction.get('area_current_m2')
                                       if traction else None),
                   'area_basis': 'current' if stage_id != 'ACT-P' else 'no_load'})
        status = ('completed' if receipt['eligible_for_followup']
                  else 'mechanical-screen-%s' % screen.get('status', 'unavailable'))
        ledger.finish(job, status, payload['receipt'])
        result = {'status': status, 'stage': stage_id, 'receipt': receipt,
                  'state': str(state_path), 'traction': traction,
                  'traction_error': traction_error, 'budget': ledger.summary()}
        _write_json(outdir / ('%s-status.json' % stage_id), result)
        return result
    except Exception as exc:
        ledger.finish(job, 'failed', {'error': str(exc)})
        return {'status': 'failed', 'stage': stage_id,
                'error': '%s: %s' % (type(exc).__name__, exc)}


def _execute_srp(contract, stage_id, parent_stage, parent_deck, base_geometry,
                 parent_state, parent_doc, parent_labels, parent_u,
                 first_deck, first_prepare, first_geometry, outdir, ledger,
                 submitter, runner, extractor, receipt_validator, screening_fn):
    step = _stage_step(contract, stage_id)
    convergence = contract['convergence']
    parent_u3 = rfp._align_u3(parent_labels, parent_u, parent_labels)
    previous_labels, previous_u = parent_labels, parent_u
    trials = []
    consecutive = 0
    for trial in range(1, convergence['max_trials'] + 1):
        if trial == 1:
            trial_deck = first_deck
            trial_prepare = first_prepare
            trial_geometry = Path(first_geometry)
        else:
            previous_state = outdir / ('%s-t%d-state.npz' % (stage_id, trial - 1))
            if not previous_state.exists():
                return {'status': 'partial-history', 'stage': stage_id,
                        'trials': trials,
                        'error': 'previous trial state is missing'}
            geometry_info = build_current_geometry(
                Path(base_geometry), previous_state, contract, step,
                outdir / ('%s-t%d-geometry.npz' % (stage_id, trial)))
            trial_geometry = Path(geometry_info['path'])
            trial_deck = outdir / ('%s-t%d.inp' % (stage_id, trial))
            trial_prepare = outdir / ('%s-t%d-prepare.json' % (stage_id, trial))
            if trial_deck.exists():
                _check_prepare_ledger(trial_prepare, trial_deck, contract, stage_id,
                                      geometry=trial_geometry)
            else:
                prep.prepare_stage(parent_deck, trial_geometry, contract, stage_id,
                                   trial_deck, trial_prepare)
        job = '%s_%s_T%d' % (contract['case'], stage_id.replace('-', '_'), trial)
        try:
            ledger.begin(job, stage_id)
        except (BudgetExhausted, ActiveJobError) as exc:
            result = {'status': 'budget-exhausted' if isinstance(exc, BudgetExhausted)
                      else 'active-job', 'stage': stage_id, 'trials': trials,
                      'error': str(exc), 'budget': ledger.summary()}
            _write_json(outdir / ('%s-status.json' % stage_id), result)
            return result
        failure, payload = _submit_trial(trial_deck, job, step, submitter, runner,
                                         extractor, receipt_validator)
        if failure is not None:
            ledger.finish(job, failure['status'], failure.get('native_receipt'))
            result = dict(failure, stage=stage_id, trials=trials)
            _write_json(outdir / ('%s-status.json' % stage_id), result)
            return result
        state_path = outdir / ('%s-t%d-state.npz' % (stage_id, trial))
        meta_path = outdir / ('%s-t%d-state.json' % (stage_id, trial))
        state_path.write_bytes(payload['npz'].read_bytes())
        meta_path.write_bytes(payload['meta'].read_bytes())
        try:
            state = _validate_state_file(state_path, contract, step,
                                         expected_labels=parent_labels)
            load_result = rfp.compute_r_load(trial_geometry, trial_deck, contract['ray'],
                                              step_marker=step)
            u3_current = rfp._align_u3(state['labels'], state['u'], parent_labels)
            u3_previous = rfp._align_u3(previous_labels, previous_u, parent_labels)
            shape = rfp.shape_metrics(
                u3_current, u3_previous, parent_u3,
                threshold=convergence['shape_relative_max'],
                resolution_m=convergence['shape_resolution_m'])
            screen = _screening(contract, stage_id, trial_deck, state_path, meta_path,
                                trial_prepare, screening_fn)
            load_pass = (load_result.get('r_load') is not None
                         and load_result['r_load'] <= convergence['r_load_max'])
            shape_pass = bool(shape.get('shape_pass'))
            screen_pass = screen.get('mechanical_screen_passed') is True
            trial_pass = bool(load_pass and shape_pass and screen_pass)
            consecutive = consecutive + 1 if trial_pass else 0
            converged = bool(consecutive >= convergence['consecutive'] and screen_pass)
            record = {
                'trial': trial, 'job': job, 'deck': str(trial_deck),
                'deck_sha256': sc.sha256_file(trial_deck),
                'geometry': str(trial_geometry),
                'state': str(state_path),
                'state_sha256': sc.sha256_file(state_path),
                'r_load': load_result.get('r_load'),
                'r_load_status': load_result.get('status'),
                'shape': shape,
                'mechanical_screen': screen,
                'load_pass': bool(load_pass), 'shape_pass': shape_pass,
                'screen_pass': screen_pass, 'trial_pass': trial_pass,
                'consecutive_pass': consecutive,
                'coupling_converged': converged,
            }
            trials.append(record)
            _write_json(outdir / ('%s-trials.json' % stage_id), {'trials': trials})
            ledger.finish(job, 'completed', payload['receipt'])
        except Exception as exc:
            ledger.finish(job, 'failed', {'error': str(exc)})
            result = {'status': 'failed', 'stage': stage_id, 'trials': trials,
                      'error': '%s: %s' % (type(exc).__name__, exc)}
            _write_json(outdir / ('%s-status.json' % stage_id), result)
            return result
        if not screen_pass:
            result = {'status': 'mechanical-screen-%s' % screen.get('status'),
                      'stage': stage_id, 'trials': trials,
                      'mechanical_screen_passed': False,
                      'mechanical_screen': screen, 'budget': ledger.summary()}
            _write_json(outdir / ('%s-status.json' % stage_id), result)
            return result
        if converged:
            if trial > 1:
                (outdir / ('%s.inp' % stage_id)).write_bytes(trial_deck.read_bytes())
                (outdir / ('%s-prepare.json' % stage_id)).write_bytes(
                    trial_prepare.read_bytes())
            final_state = outdir / ('%s-state.npz' % stage_id)
            final_meta = outdir / ('%s-state.json' % stage_id)
            final_state.write_bytes(state_path.read_bytes())
            final_meta.write_bytes(meta_path.read_bytes())
            receipt = _write_receipt(
                outdir, contract, stage_id, outdir / ('%s.inp' % stage_id),
                final_state, final_meta, payload['receipt'], parent_doc, screen,
                expected_labels=parent_labels,
                extra={'trial': trial, 'coupling_converged': True,
                       'trial_history': trials})
            result = {'status': 'completed', 'stage': stage_id,
                      'receipt': receipt, 'state': str(final_state),
                      'trials': trials, 'budget': ledger.summary()}
            _write_json(outdir / ('%s-status.json' % stage_id), result)
            return result
        previous_labels, previous_u = state['labels'], state['u']
    result = {'status': 'criterion-not-met', 'stage': stage_id, 'trials': trials,
              'budget': ledger.summary()}
    _write_json(outdir / ('%s-status.json' % stage_id), result)
    return result


def run_stage(contract_path: Path, stage_id: str, outdir: Path, *,
              source: Optional[Path] = None, geometry: Optional[Path] = None,
              parent_state: Optional[Path] = None,
              parent_receipt: Optional[Path] = None,
              runner=None, submitter: Optional[Callable] = None,
              extractor: Optional[Callable] = None,
              receipt_validator: Optional[Callable] = None,
              screening_fn: Optional[Callable] = None,
              dry_run: bool = True, approved: bool = False,
              approval_token: Optional[str] = None) -> dict:
    contract = _load_json(contract_path)
    cac.validate_contract(contract)
    if stage_id not in cac.STAGE_IDS:
        raise PilotError('unknown stage %r' % stage_id)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stage = next(item for item in contract['stages'] if item['id'] == stage_id)
    parent_stage = stage['parent']
    is_v2 = contract.get('schema') == cac.SCHEMA_V2

    existing_receipt_path = outdir / ('%s-receipt.json' % stage_id)
    if existing_receipt_path.exists() and parent_stage is not None:
        if parent_receipt is None:
            raise PilotError('existing receipt requires its parent receipt for resume')
        try:
            existing = load_state_receipt(existing_receipt_path, contract, stage_id,
                                          require_eligible=False)
            parent_doc = _load_json(Path(parent_receipt))
            if existing['receipt'].get('parent_state_sha256') != parent_doc.get('state_sha256'):
                raise StateReceiptError('existing receipt has a different parent')
            return {'status': 'already-complete', 'stage': stage_id,
                    'receipt': existing['receipt'], 'state': str(existing['path'])}
        except StateReceiptError:
            pass
    elif existing_receipt_path.exists():
        existing = load_state_receipt(existing_receipt_path, contract, stage_id,
                                      require_eligible=False)
        return {'status': 'already-complete', 'stage': stage_id,
                'receipt': existing['receipt'], 'state': str(existing['path'])}

    parent_doc = None
    expected_labels = None
    parent_labels = None
    parent_u = None
    parent_deck = None
    base_geometry = None
    if parent_stage is not None:
        if parent_state is None or parent_receipt is None:
            raise PilotError('stage %s requires parent state and parent receipt' % stage_id)
        parent = load_state_receipt(Path(parent_receipt), contract, parent_stage,
                                    state_path=Path(parent_state),
                                    require_eligible=True)
        parent_doc = parent['receipt']
        expected_labels = parent['labels']
        parent_labels = parent['labels']
        parent_u = parent['u']
        if parent_doc.get('step') != _stage_step(contract, parent_stage):
            raise StateReceiptError('parent receipt step differs from the contract')
        if parent_doc.get('eligible_for_followup') is not True:
            raise StateReceiptError('parent receipt is not eligible for follow-up')

    deck_path = outdir / ('%s.inp' % stage_id)
    prepare_ledger_path = outdir / ('%s-prepare.json' % stage_id)
    current_geometry = None
    if stage_id == 'ACT-P':
        source_path = Path(source) if source is not None else Path(contract['source']['path'])
        if deck_path.exists():
            _check_prepare_ledger(prepare_ledger_path, deck_path, contract, stage_id)
        else:
            prep.prepare_preload(source_path, contract, deck_path, prepare_ledger_path)
    elif is_v2:
        parent_deck = outdir / ('%s.inp' % parent_stage)
        if not parent_deck.exists():
            raise PilotError('parent deck is missing: %s' % parent_deck)
        if deck_path.exists():
            _check_prepare_ledger(prepare_ledger_path, deck_path, contract, stage_id)
        else:
            prep.prepare_stage(parent_deck, None, contract, stage_id,
                               deck_path, prepare_ledger_path)
    else:
        base_geometry = _base_geometry(contract, geometry)
        if parent_state is None:
            raise PilotError('stage %s requires a parent state geometry' % stage_id)
        current_geometry = build_current_geometry(
            base_geometry, Path(parent_state), contract,
            _stage_step(contract, parent_stage), outdir / ('%s-parent-geometry.npz' % stage_id))
        parent_deck = outdir / ('%s.inp' % parent_stage)
        if not parent_deck.exists():
            raise PilotError('parent deck is missing: %s' % parent_deck)
        if deck_path.exists():
            _check_prepare_ledger(prepare_ledger_path, deck_path, contract, stage_id,
                                  geometry=Path(current_geometry['path']))
        else:
            prep.prepare_stage(parent_deck, current_geometry['path'], contract, stage_id,
                               deck_path, prepare_ledger_path)

    v2_geometry_path = None
    if is_v2:
        v2_geometry_path = geometry
        if v2_geometry_path is None and contract.get('base_geometry'):
            v2_geometry_path = Path(contract['base_geometry']['path'])
        if v2_geometry_path is not None:
            _check_v2_geometry(Path(v2_geometry_path), contract, deck_path)

    cac.write_json(outdir / 'extraction-contract.json',
                   cac.extraction_contract(contract))
    ledger = PilotLedger(outdir / 'submission-ledger.json', contract['submission_budget'])
    plan = {'status': 'dry-run' if dry_run else 'ready',
            'stage': stage_id, 'deck': str(deck_path),
            'parent_stage': parent_stage,
            'changed_ends': stage['changes'],
            'budget': ledger.summary()}
    if dry_run:
        return plan
    if not approved:
        return {'status': 'preflight-rejected', 'stage': stage_id,
                'error': 'native submission requires explicit approved=True'}
    if not approval_token or approval_token.strip() != contract['contract_sha256']:
        return {'status': 'preflight-rejected', 'stage': stage_id,
                'error': 'native submission requires a matching approval token'}
    if contract.get('native_submission_approved') is not False:
        raise PreflightError('contract approval flag changed; preparation contract is invalid')

    if is_v2:
        return _execute_fixed_traction(
            contract, stage_id, deck_path, prepare_ledger_path, outdir, ledger,
            submitter, runner, extractor, receipt_validator, screening_fn,
            parent_doc, parent_labels, v2_geometry_path)
    if stage_id == 'ACT-P':
        return _execute_preload(contract, stage_id, deck_path, prepare_ledger_path,
                                outdir, ledger, submitter, runner, extractor,
                                receipt_validator, screening_fn, parent_doc)
    if (outdir / ('%s-trials.json' % stage_id)).exists():
        raise PilotError('partial SRP trial history exists for %s; inspect or recover '
                         'the trial directory before rerunning' % stage_id)
    return _execute_srp(contract, stage_id, parent_stage, parent_deck, base_geometry,
                        Path(parent_state), parent_doc, parent_labels, parent_u,
                        deck_path, prepare_ledger_path, current_geometry['path'],
                        outdir, ledger, submitter, runner, extractor,
                        receipt_validator, screening_fn)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--stage', required=True, choices=cac.STAGE_IDS)
    parser.add_argument('--outdir', required=True, type=Path)
    parser.add_argument('--source', type=Path)
    parser.add_argument('--geometry', type=Path,
                        help='reference mesh: required for v1 SRP preparation; '
                             'used for v2 current-area postprocessing, not deck generation')
    parser.add_argument('--parent-state', type=Path)
    parser.add_argument('--parent-receipt', type=Path)
    parser.add_argument('--runner', choices=('ssh', 'none'), default='none')
    parser.add_argument('--ssh-host', default=None)
    parser.add_argument('--remote-temp', default=None)
    parser.add_argument('--execute', action='store_true')
    parser.add_argument('--approval-token', type=Path,
                        help='file containing the frozen contract digest')
    args = parser.parse_args(argv)
    approved = False
    token = None
    if args.execute:
        if args.approval_token is None:
            parser.error('--execute requires --approval-token')
        token = args.approval_token.read_text(encoding='utf-8').strip()
        contract = _load_json(args.contract)
        if token != contract.get('contract_sha256'):
            parser.error('approval token does not match the contract digest')
        approved = True
    runner = None
    if args.execute and args.runner == 'ssh':
        if not args.ssh_host or not args.remote_temp:
            parser.error('--ssh-host and --remote-temp are required for SSH execution')
        contract = _load_json(args.contract)
        extraction_path = args.outdir / 'extraction-contract.json'
        cac.write_json(extraction_path, cac.extraction_contract(contract))
        runner = rfp.SshRunner(args.outdir, extraction_path, 'cable-actuation',
                               args.ssh_host, args.remote_temp)
    result = run_stage(args.contract, args.stage, args.outdir,
                       source=args.source, geometry=args.geometry,
                       parent_state=args.parent_state, parent_receipt=args.parent_receipt,
                       runner=runner, dry_run=not args.execute, approved=approved,
                       approval_token=token)
    print(json.dumps(result, indent=2, default=str))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
