import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
import run_cable_actuation_pilot as pilot
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_case.json').read_text(encoding='utf-8'))


def _contract_path(tmp_path, case=None):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(case or CASE))
    path = tmp_path / 'contract.json'
    cac.write_json(path, contract)
    return path, contract


def _geometry(tmp_path):
    deck = sc.parse_deck(FIXTURE)
    part = deck.parts['MEMBRANE']
    labels = sorted(part['nodes'])
    xyz = np.asarray([deck.instance_point('MEMBRANE-1', label) for label in labels],
                     dtype=float)
    conn = [tuple(int(v) for v in row)
            for _, etype, row in part['elements'] if etype == 'S8R5']
    path = tmp_path / 'geometry.npz'
    np.savez_compressed(
        path,
        node_labels=np.asarray(labels, dtype=np.int64),
        node_xyz_m=xyz,
        connectivity_S8R5=np.asarray(conn, dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8),
    )
    return path, np.asarray(labels, dtype=np.int64)


def _labels():
    deck = sc.parse_deck(FIXTURE)
    return np.asarray(sorted(deck.parts['MEMBRANE']['nodes']), dtype=np.int64)


def _submitter(tmp_path, valid=True):
    def submit(deck, job):
        native = tmp_path / 'native' / job
        native.mkdir(parents=True)
        (native / (job + '.sta')).write_text('THE ANALYSIS HAS COMPLETED SUCCESSFULLY\n',
                                             encoding='utf-8')
        (native / (job + '.msg')).write_text('', encoding='utf-8')
        (native / (job + '.dat')).write_text('data\n', encoding='utf-8')
        if valid:
            (native / (job + '.odb')).write_bytes(b'odb')
        return native
    return submit


def _extractor(tmp_path, labels=None, u=None):
    labels = _labels() if labels is None else labels
    u = np.zeros((len(labels), 3)) if u is None else u

    def extract(job, deck, step):
        state = tmp_path / 'extracted' / (job + '.npz')
        state.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            state,
            **{'labels__MEMBRANE-1': np.asarray(labels, dtype=np.int64),
               'terminal__%s__MEMBRANE-1__U' % step: np.asarray(u, dtype=float)})
        meta = tmp_path / 'extracted' / (job + '.json')
        meta.write_text(json.dumps({'step': step}), encoding='utf-8')
        return state, meta
    return extract


def _screen_pass(contract, state, meta):
    return {'status': 'pass', 'mechanical_screen_passed': True}


def _screen_fail(contract, state, meta):
    return {'status': 'unavailable', 'mechanical_screen_passed': False}


def _run(tmp_path, stage, outdir, **kwargs):
    contract_path, contract = _contract_path(tmp_path)
    kwargs.setdefault('approval_token', contract['contract_sha256'])
    return pilot.run_stage(contract_path, stage, outdir, **kwargs)


def _run_preload(tmp_path, outdir, **kwargs):
    return _run(tmp_path, 'ACT-P', outdir, source=FIXTURE,
                submitter=_submitter(tmp_path),
                extractor=_extractor(tmp_path), screening_fn=_screen_pass,
                dry_run=False, approved=True, **kwargs)


def test_dry_run_prepares_without_submission(tmp_path):
    contract_path, _ = _contract_path(tmp_path)
    result = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out',
                             source=FIXTURE, dry_run=True)
    assert result['status'] == 'dry-run'
    assert (tmp_path / 'out' / 'ACT-P.inp').exists()
    assert not (tmp_path / 'out' / 'ACT-P-receipt.json').exists()
    assert not (tmp_path / 'out' / 'submission-ledger.json').exists()


def test_native_without_explicit_approval_is_rejected(tmp_path):
    contract_path, _ = _contract_path(tmp_path)
    result = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out',
                             source=FIXTURE, submitter=_submitter(tmp_path),
                             extractor=_extractor(tmp_path), dry_run=False,
                             approved=False)
    assert result['status'] == 'preflight-rejected'
    assert not (tmp_path / 'out' / 'ACT-P-receipt.json').exists()
    missing_token = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out2',
                                    source=FIXTURE, submitter=_submitter(tmp_path),
                                    extractor=_extractor(tmp_path), dry_run=False,
                                    approved=True)
    assert missing_token['status'] == 'preflight-rejected'
    assert 'approval token' in missing_token['error']


def test_mock_full_branch_and_lineage(tmp_path):
    out = tmp_path / 'out'
    p = _run_preload(tmp_path, out)
    assert p['status'] == 'completed'
    assert p['receipt']['eligible_for_followup'] is True
    geometry, _ = _geometry(tmp_path)
    n = _run(tmp_path, 'ACT-N', out, geometry=geometry,
             parent_state=out / 'ACT-P-state.npz',
             parent_receipt=out / 'ACT-P-receipt.json',
             submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
             screening_fn=_screen_pass, dry_run=False, approved=True)
    assert n['status'] == 'completed', n
    h = _run(tmp_path, 'ACT-H', out, geometry=geometry,
             parent_state=out / 'ACT-N-state.npz',
             parent_receipt=out / 'ACT-N-receipt.json',
             submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
             screening_fn=_screen_pass, dry_run=False, approved=True)
    d = _run(tmp_path, 'ACT-D', out, geometry=geometry,
             parent_state=out / 'ACT-N-state.npz',
             parent_receipt=out / 'ACT-N-receipt.json',
             submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
             screening_fn=_screen_pass, dry_run=False, approved=True)
    assert h['status'] == d['status'] == 'completed'
    n_state = (out / 'ACT-N-receipt.json').read_text(encoding='utf-8')
    n_doc = json.loads(n_state)
    assert h['receipt']['parent_state_sha256'] == n_doc['state_sha256']
    assert d['receipt']['parent_state_sha256'] == n_doc['state_sha256']
    assert h['receipt']['parent_stage'] == 'ACT-N'
    assert d['receipt']['parent_stage'] == 'ACT-N'
    ledger = json.loads((out / 'submission-ledger.json').read_text(encoding='utf-8'))
    assert ledger['global_used'] == 4
    assert ledger['stage_used'] == {'act_p': 1, 'act_n': 1, 'act_h': 1,
                                    'act_d': 1, 'act_c': 0}


def test_resume_returns_existing_receipt(tmp_path):
    out = tmp_path / 'out'
    first = _run_preload(tmp_path, out)
    second = _run_preload(tmp_path, out)
    assert second['status'] == 'already-complete'
    assert second['receipt']['state_sha256'] == first['receipt']['state_sha256']


def test_missing_parent_state_is_rejected(tmp_path):
    out = tmp_path / 'out'
    _run_preload(tmp_path, out)
    geometry, _ = _geometry(tmp_path)
    contract_path, _ = _contract_path(tmp_path)
    with pytest.raises(pilot.PilotError):
        pilot.run_stage(contract_path, 'ACT-N', out, geometry=geometry,
                        dry_run=False, approved=True)


def test_ineligible_parent_is_rejected(tmp_path):
    out = tmp_path / 'out'
    p = _run(tmp_path, 'ACT-P', out, source=FIXTURE,
             submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
             screening_fn=_screen_fail, dry_run=False, approved=True)
    assert p['receipt']['eligible_for_followup'] is False
    geometry, _ = _geometry(tmp_path)
    with pytest.raises(pilot.StateReceiptError, match='not eligible'):
        _run(tmp_path, 'ACT-N', out, geometry=geometry,
             parent_state=out / 'ACT-P-state.npz',
             parent_receipt=out / 'ACT-P-receipt.json',
             submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
             screening_fn=_screen_pass, dry_run=False, approved=True)


def test_budget_exhaustion_is_reported(tmp_path):
    case = copy.deepcopy(CASE)
    case['submission_budget'] = dict(case['submission_budget'])
    case['submission_budget'].update({'act_p': 0, 'total': 18})
    contract_path, contract = _contract_path(tmp_path, case)
    result = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out',
                             source=FIXTURE, submitter=_submitter(tmp_path),
                             extractor=_extractor(tmp_path), screening_fn=_screen_pass,
                             dry_run=False, approved=True,
                             approval_token=contract['contract_sha256'])
    assert result['status'] == 'budget-exhausted'


def test_active_job_guard(tmp_path):
    out = tmp_path / 'out'
    _run_preload(tmp_path, out)
    receipt = json.loads((out / 'ACT-P-receipt.json').read_text(encoding='utf-8'))
    (out / 'ACT-P-receipt.json').unlink()
    (out / 'ACT-P-state.npz').unlink()
    ledger_path = out / 'submission-ledger.json'
    ledger = json.loads(ledger_path.read_text(encoding='utf-8'))
    ledger['active'] = {'job': 'stuck', 'stage': 'ACT-P', 'started_utc': 'x'}
    ledger_path.write_text(json.dumps(ledger), encoding='utf-8')
    result = _run(tmp_path, 'ACT-P', out, source=FIXTURE,
                  submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
                  screening_fn=_screen_pass, dry_run=False, approved=True)
    assert result['status'] == 'active-job'


def test_invalid_native_receipt_is_reported(tmp_path):
    out = tmp_path / 'out'
    contract_path, contract = _contract_path(tmp_path)
    result = pilot.run_stage(contract_path, 'ACT-P', out,
                             source=FIXTURE,
                             submitter=_submitter(tmp_path, valid=False),
                             extractor=_extractor(tmp_path), screening_fn=_screen_pass,
                             dry_run=False, approved=True,
                             approval_token=contract['contract_sha256'])
    assert result['status'] == 'native-failure'
    ledger = json.loads((out / 'submission-ledger.json').read_text(encoding='utf-8'))
    assert ledger['submissions'][0]['status'] == 'native-failure'


def test_label_mismatch_rejects_the_stage(tmp_path):
    out = tmp_path / 'out'
    contract_path, contract = _contract_path(tmp_path)
    labels = _labels() + 1000
    result = pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                             submitter=_submitter(tmp_path),
                             extractor=_extractor(tmp_path, labels=labels),
                             screening_fn=_screen_pass, dry_run=False, approved=True,
                             approval_token=contract['contract_sha256'])
    assert result['status'] == 'failed'
    assert not (out / 'ACT-P-receipt.json').exists()


def test_wrong_parent_stage_is_rejected(tmp_path):
    out = tmp_path / 'out'
    _run_preload(tmp_path, out)
    geometry, _ = _geometry(tmp_path)
    with pytest.raises((pilot.PilotError, pilot.StateReceiptError)):
        _run(tmp_path, 'ACT-D', out, geometry=geometry,
             parent_state=out / 'ACT-P-state.npz',
             parent_receipt=out / 'ACT-P-receipt.json',
             submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
             screening_fn=_screen_pass, dry_run=False, approved=True)


def test_act_c_is_blocked_by_default_zero_budget(tmp_path):
    out = tmp_path / 'out'
    _run_preload(tmp_path, out)
    geometry, _ = _geometry(tmp_path)
    _run(tmp_path, 'ACT-N', out, geometry=geometry,
         parent_state=out / 'ACT-P-state.npz',
         parent_receipt=out / 'ACT-P-receipt.json',
         submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
         screening_fn=_screen_pass, dry_run=False, approved=True)
    _run(tmp_path, 'ACT-D', out, geometry=geometry,
         parent_state=out / 'ACT-N-state.npz',
         parent_receipt=out / 'ACT-N-receipt.json',
         submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
         screening_fn=_screen_pass, dry_run=False, approved=True)
    result = _run(tmp_path, 'ACT-C', out, geometry=geometry,
                  parent_state=out / 'ACT-D-state.npz',
                  parent_receipt=out / 'ACT-D-receipt.json',
                  submitter=_submitter(tmp_path), extractor=_extractor(tmp_path),
                  screening_fn=_screen_pass, dry_run=False, approved=True)
    assert result['status'] == 'budget-exhausted'
