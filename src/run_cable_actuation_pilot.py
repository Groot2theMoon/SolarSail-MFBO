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
    if list(receipt.get('ray', [])) != [float(v) for v in contract['ray']]:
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


def _reference_labels(deck_path: Path, contract: dict) -> np.ndarray:
    deck = sc.parse_deck(Path(deck_path))
    part = deck.parts[contract['membrane']['part']]
    return np.asarray(sorted(int(label) for label in part['nodes']), dtype=np.int64)


def _default_screening(contract: dict, state_path: Path, metadata_path: Path) -> dict:
    return {'status': 'unavailable',
            'mechanical_screen_passed': False,
            'reason': 'numeric mechanical-screening gates are not approved'}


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
    if geometry is not None:
        recorded = doc.get('geometry') or {}
        if recorded.get('sha256') != sc.sha256_file(Path(geometry)):
            raise PilotError('prepare ledger geometry digest differs')
    return doc


def _write_receipt(outdir: Path, contract: dict, stage_id: str, deck: Path,
                   state_path: Path, metadata_path: Path, native: dict,
                   parent_receipt: Optional[dict], screening: dict,
                   expected_labels=None) -> dict:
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
        'ray': list(contract['ray']),
        'deck_sha256': sc.sha256_file(deck),
        'state_path': str(state_path),
        'state_sha256': sc.sha256_file(state_path),
        'labels_sha256': _labels_digest(state['labels']),
        'metadata_path': str(metadata_path),
        'native': native,
        'native_completed': True,
        'state_export_valid': state_ok,
        'mechanical_screen_passed': passed,
        'eligible_for_followup': eligible,
        'screening': screening,
        'success': True,
        'created_utc': _utc_now(),
    }
    path = outdir / ('%s-receipt.json' % stage_id)
    _write_json(path, receipt)
    return receipt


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
    if parent_stage is not None:
        if parent_state is None or parent_receipt is None:
            raise PilotError('stage %s requires parent state and parent receipt' % stage_id)
        parent = load_state_receipt(Path(parent_receipt), contract, parent_stage,
                                    state_path=Path(parent_state),
                                    require_eligible=True)
        parent_doc = parent['receipt']
        expected_labels = parent['labels']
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

    job = '%s_%s' % (contract['case'], stage_id.replace('-', '_'))
    try:
        ledger.begin(job, stage_id)
    except (BudgetExhausted, ActiveJobError) as exc:
        return {'status': 'budget-exhausted' if isinstance(exc, BudgetExhausted)
                else 'active-job', 'stage': stage_id, 'error': str(exc)}
    try:
        if submitter is None:
            if runner is None:
                raise PilotError('native runner or submitter is required')
            native = Path(runner.submit(deck_path, job,
                                        Path(__file__).parent / 'export_fixed_anchor_state.py'))
        else:
            native = Path(submitter(deck_path, job))
        validator = receipt_validator or rfp.verify_native_receipt
        native_receipt = validator(native, job)
        if not native_receipt.get('valid'):
            ledger.finish(job, 'native-failure', native_receipt)
            return {'status': 'native-failure', 'stage': stage_id,
                    'native_receipt': native_receipt}
        if extractor is not None:
            npz, meta = extractor(job, deck_path, _stage_step(contract, stage_id))
        elif runner is not None:
            npz, meta = runner.extract(job, deck_path, _stage_step(contract, stage_id))
        else:
            raise PilotError('extractor or runner is required')
        state_path = outdir / ('%s-state.npz' % stage_id)
        meta_path = outdir / ('%s-state.json' % stage_id)
        state_path.write_bytes(Path(npz).read_bytes())
        meta_path.write_bytes(Path(meta).read_bytes())
        screen = (screening_fn(contract, state_path, meta_path)
                  if screening_fn is not None else _default_screening(contract, state_path, meta_path))
        reference_labels = _reference_labels(deck_path, contract)
        receipt = _write_receipt(outdir, contract, stage_id, deck_path, state_path,
                                 meta_path, native_receipt, parent_doc, screen,
                                 expected_labels=reference_labels)
        status = 'completed' if receipt['eligible_for_followup'] else 'screening-unavailable'
        ledger.finish(job, status, native_receipt)
        payload = {'status': status, 'stage': stage_id, 'receipt': receipt,
                   'state': str(state_path), 'budget': ledger.summary()}
        _write_json(outdir / ('%s-status.json' % stage_id), payload)
        return payload
    except Exception as exc:
        ledger.finish(job, 'failed', {'error': str(exc)})
        return {'status': 'failed', 'stage': stage_id, 'error': str(exc)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--stage', required=True, choices=cac.STAGE_IDS)
    parser.add_argument('--outdir', required=True, type=Path)
    parser.add_argument('--source', type=Path)
    parser.add_argument('--geometry', type=Path)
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
        runner = rfp.SshRunner(args.outdir, args.contract, 'cable-actuation', args.ssh_host,
                               args.remote_temp)
    result = run_stage(args.contract, args.stage, args.outdir,
                       source=args.source, geometry=args.geometry,
                       parent_state=args.parent_state, parent_receipt=args.parent_receipt,
                       runner=runner, dry_run=not args.execute, approved=approved,
                       approval_token=token)
    print(json.dumps(result, indent=2, default=str))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
