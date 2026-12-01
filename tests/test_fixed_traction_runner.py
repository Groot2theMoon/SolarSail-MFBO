import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
import fixed_surface_traction as fst
import prepare_cable_actuation_case as prep
import run_cable_actuation_pilot as pilot
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_fixed_traction_case.json')
                  .read_text(encoding='utf-8'))


def _contract_path(tmp_path):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    path = tmp_path / 'contract.json'
    cac.write_json(path, contract)
    return path, contract


def _labels():
    return np.asarray(sorted(sc.parse_deck(FIXTURE).parts['MEMBRANE']['nodes']),
                      dtype=np.int64)


def _geometry(tmp_path):
    deck = sc.parse_deck(FIXTURE)
    labels = _labels()
    coords = np.asarray([deck.instance_point('MEMBRANE-1', int(v)) for v in labels])
    path = tmp_path / 'geometry.npz'
    np.savez_compressed(
        path, node_labels=labels, node_xyz_m=coords,
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    return path


def _submitter(tmp_path, fail=False):
    calls = []

    def submit(deck, job):
        calls.append(job)
        if fail:
            raise RuntimeError('synthetic launcher failure')
        native = tmp_path / 'native' / job
        native.mkdir(parents=True)
        (native / (job + '.sta')).write_text('THE ANALYSIS HAS COMPLETED SUCCESSFULLY\n',
                                             encoding='utf-8')
        (native / (job + '.msg')).write_text('', encoding='utf-8')
        (native / (job + '.dat')).write_text('data\n', encoding='utf-8')
        (native / (job + '.odb')).write_bytes(b'odb')
        return native
    return submit, calls


def _extractor(tmp_path):
    labels = _labels()
    deck = sc.parse_deck(FIXTURE)
    coords = np.asarray([deck.instance_point('MEMBRANE-1', int(v)) for v in labels])

    def extract(job, deck, step):
        state = tmp_path / 'extracted' / (job + '.npz')
        state.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            state,
            **{'labels__MEMBRANE-1': labels,
               'terminal__%s__MEMBRANE-1__U' % step: np.zeros((len(labels), 3)),
               'terminal__%s__MEMBRANE-1__COORD' % step: coords})
        meta = tmp_path / 'extracted' / (job + '.json')
        meta.write_text(json.dumps({'step': step}), encoding='utf-8')
        return state, meta
    return extract


def _screen_pass(contract, state, meta):
    return {'status': 'pass', 'mechanical_screen_passed': True}


def test_v2_single_submission_per_stage_and_traction_receipt(tmp_path):
    contract_path, contract = _contract_path(tmp_path)
    geometry = _geometry(tmp_path)
    submit, calls = _submitter(tmp_path)
    extractor = _extractor(tmp_path)
    out = tmp_path / 'out'
    p = pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p
    n = pilot.run_stage(contract_path, 'ACT-N', out, geometry=geometry,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'completed', n
    h = pilot.run_stage(contract_path, 'ACT-H', out, geometry=geometry,
                        parent_state=out / 'ACT-N-state.npz',
                        parent_receipt=out / 'ACT-N-receipt.json',
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    d = pilot.run_stage(contract_path, 'ACT-D', out, geometry=geometry,
                        parent_state=out / 'ACT-N-state.npz',
                        parent_receipt=out / 'ACT-N-receipt.json',
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert h['status'] == d['status'] == 'completed'
    assert len(calls) == 4
    assert n['receipt']['load_model'] == fst.LOAD_MODEL
    assert n['receipt']['srp_convergence'] == 'not_applicable'
    assert n['receipt']['analysis_completed'] is True
    assert n['receipt']['screening_status'] == 'pass'
    assert n['receipt']['current_area_m2'] == pytest.approx(1.0)
    assert n['receipt']['traction']['force_N'] == pytest.approx(
        [0.0, 0.0, -contract['traction']['magnitude_Pa']])
    assert h['receipt']['parent_state_sha256'] == json.loads(
        (out / 'ACT-N-receipt.json').read_text(encoding='utf-8'))['state_sha256']
    assert d['receipt']['parent_stage'] == 'ACT-N'
    ledger = json.loads((out / 'submission-ledger.json').read_text(encoding='utf-8'))
    assert ledger['stage_used'] == {'act_p': 1, 'act_n': 1, 'act_h': 1,
                                    'act_d': 1, 'act_c': 0}


def test_v2_does_not_call_srp_load_or_rload(tmp_path, monkeypatch):
    contract_path, contract = _contract_path(tmp_path)
    geometry = _geometry(tmp_path)
    submit, calls = _submitter(tmp_path)
    extractor = _extractor(tmp_path)
    out = tmp_path / 'out'
    pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                    submitter=submit, extractor=extractor, screening_fn=_screen_pass,
                    dry_run=False, approved=True,
                    approval_token=contract['contract_sha256'])
    import prepare_cable_actuation_case as prep
    import run_fixed_anchor_problem as rfp
    monkeypatch.setattr(rfp, 'compute_r_load',
                        lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError('SRP r_load called')))
    monkeypatch.setattr(prep, '_srp_loads',
                        lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError('SRP loads called')))
    n = pilot.run_stage(contract_path, 'ACT-N', out, geometry=geometry,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'completed', n
    assert len(calls) == 2


def test_traction_uses_the_current_stage_state(tmp_path):
    contract_path, contract = _contract_path(tmp_path)
    geometry = _geometry(tmp_path)
    submit, _ = _submitter(tmp_path)
    out = tmp_path / 'out'
    pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                    submitter=submit, extractor=_extractor(tmp_path),
                    screening_fn=_screen_pass, dry_run=False, approved=True,
                    approval_token=contract['contract_sha256'])
    labels = _labels()
    deck = sc.parse_deck(FIXTURE)
    coords = np.asarray([deck.instance_point('MEMBRANE-1', int(v)) for v in labels])
    coords[:, :2] *= 2.0
    state = tmp_path / 'area4.npz'
    np.savez_compressed(
        state,
        **{'labels__MEMBRANE-1': labels,
           'terminal__Step-ACT-N__MEMBRANE-1__U': np.zeros((len(labels), 3)),
           'terminal__Step-ACT-N__MEMBRANE-1__COORD': coords})
    meta = tmp_path / 'area4.json'
    meta.write_text(json.dumps({'step': 'Step-ACT-N'}), encoding='utf-8')
    n = pilot.run_stage(contract_path, 'ACT-N', out, geometry=geometry,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit,
                        extractor=lambda job, deck_path, step: (state, meta),
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'completed', n
    receipt = n['receipt']
    assert receipt['current_area_m2'] == pytest.approx(4.0)
    assert receipt['traction']['force_N'] == pytest.approx(
        [0.0, 0.0, -4.0 * contract['traction']['magnitude_Pa']])
    assert receipt['traction']['state_sha256'] == receipt['state_sha256']
    assert receipt['traction']['step'] == 'Step-ACT-N'


def test_traction_result_must_match_the_terminal_state(tmp_path, monkeypatch):
    contract_path, contract = _contract_path(tmp_path)
    geometry = _geometry(tmp_path)
    submit, _ = _submitter(tmp_path)
    out = tmp_path / 'out'
    pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                    submitter=submit, extractor=_extractor(tmp_path),
                    screening_fn=_screen_pass, dry_run=False, approved=True,
                    approval_token=contract['contract_sha256'])
    real = fst.evaluate_state

    def wrong_step(*args, **kwargs):
        result = real(*args, **kwargs)
        result['step'] = 'Step-ACT-P'
        return result

    monkeypatch.setattr(pilot.fst, 'evaluate_state', wrong_step)
    n = pilot.run_stage(contract_path, 'ACT-N', out, geometry=geometry,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit, extractor=_extractor(tmp_path),
                        dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'mechanical-screen-unavailable', n
    assert 'does not match' in n['receipt']['traction_error']


def test_missing_geometry_blocks_followup(tmp_path):
    contract_path, contract = _contract_path(tmp_path)
    submit, _ = _submitter(tmp_path)
    extractor = _extractor(tmp_path)
    out = tmp_path / 'out'
    p = pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p
    n = pilot.run_stage(contract_path, 'ACT-N', out,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit, extractor=extractor,
                        dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'mechanical-screen-unavailable', n
    assert n['receipt']['eligible_for_followup'] is False
    with pytest.raises(pilot.StateReceiptError, match='not eligible'):
        pilot.run_stage(contract_path, 'ACT-H', out,
                        parent_state=out / 'ACT-N-state.npz',
                        parent_receipt=out / 'ACT-N-receipt.json',
                        submitter=submit, extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])


def test_v2_failed_launcher_is_not_retried(tmp_path):
    contract_path, contract = _contract_path(tmp_path)
    submit, calls = _submitter(tmp_path, fail=True)
    result = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out',
                             source=FIXTURE, submitter=submit,
                             extractor=_extractor(tmp_path), screening_fn=_screen_pass,
                             dry_run=False, approved=True,
                             approval_token=contract['contract_sha256'])
    assert result['status'] == 'failed'
    assert len(calls) == 1


def test_geometry_hash_mismatch_blocks_before_submission(tmp_path):
    geometry = _geometry(tmp_path)
    case = copy.deepcopy(CASE)
    case['base_geometry'] = str(geometry)
    contract = cac.build_contract(FIXTURE, case)
    contract_path = tmp_path / 'contract-with-geometry.json'
    cac.write_json(contract_path, contract)
    submit, calls = _submitter(tmp_path)
    out = tmp_path / 'out'
    p = pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                        submitter=submit, extractor=_extractor(tmp_path),
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p
    assert len(calls) == 1
    z = np.load(geometry)
    payload = {key: z[key] for key in z.files}
    payload['note'] = np.asarray(['same-coordinates-different-bytes'])
    altered = tmp_path / 'altered-geometry.npz'
    np.savez_compressed(altered, **payload)
    with pytest.raises(pilot.PilotError, match='frozen base_geometry'):
        pilot.run_stage(contract_path, 'ACT-N', out, geometry=altered,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit, extractor=_extractor(tmp_path),
                        dry_run=True)
    assert len(calls) == 1


def test_geometry_coordinate_mismatch_blocks_before_submission(tmp_path):
    geometry = _geometry(tmp_path)
    case = copy.deepcopy(CASE)
    case['base_geometry'] = str(geometry)
    contract = cac.build_contract(FIXTURE, case)
    contract_path = tmp_path / 'contract-with-geometry.json'
    cac.write_json(contract_path, contract)
    submit, calls = _submitter(tmp_path)
    out = tmp_path / 'out'
    p = pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                        submitter=submit, extractor=_extractor(tmp_path),
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p
    assert len(calls) == 1
    z = np.load(geometry)
    payload = {key: z[key] for key in z.files}
    coords = np.asarray(payload['node_xyz_m'], dtype=float).copy()
    coords[:, 0] *= 2.0
    payload['node_xyz_m'] = coords
    altered = tmp_path / 'altered-coordinates.npz'
    np.savez_compressed(altered, **payload)
    with pytest.raises(prep.PrepareError, match='coordinates differ'):
        pilot.run_stage(contract_path, 'ACT-N', out, geometry=altered,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=submit, extractor=_extractor(tmp_path),
                        dry_run=True)
    assert len(calls) == 1


def test_geometry_connectivity_mismatch_is_rejected(tmp_path):
    geometry = _geometry(tmp_path)
    _, contract = _contract_path(tmp_path)
    z = np.load(geometry)
    payload = {key: z[key] for key in z.files}
    conn = np.asarray(payload['connectivity_S8R5'], dtype=np.int64).copy()
    conn[0, 1], conn[0, 3] = conn[0, 3], conn[0, 1]
    payload['connectivity_S8R5'] = conn
    altered = tmp_path / 'altered-connectivity.npz'
    np.savez_compressed(altered, **payload)
    with pytest.raises(prep.PrepareError, match='connectivity differs'):
        prep.validate_geometry_identity(altered, contract, FIXTURE)


def test_resume_revalidates_the_actual_deck_and_load_contract(tmp_path):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    out = tmp_path / 'prepared'
    prep.prepare_all(source, contract, out, None)
    deck = out / 'ACT-N.inp'
    ledger = out / 'ACT-N-prepare.json'
    pilot._check_prepare_ledger(ledger, deck, contract, 'ACT-N')
    text = deck.read_text(encoding='utf-8').replace('follower=NO', 'follower=YES', 1)
    deck.write_text(text, encoding='utf-8')
    doc = json.loads(ledger.read_text(encoding='utf-8'))
    doc['output']['sha256'] = pilot.sc.sha256_file(deck)
    ledger.write_text(json.dumps(doc), encoding='utf-8')
    with pytest.raises(cac.ActuationContractError, match='FOLLOWER'):
        pilot._check_prepare_ledger(ledger, deck, contract, 'ACT-N')


def test_v2_receipt_rejects_a_different_load_model(tmp_path):
    contract_path, contract = _contract_path(tmp_path)
    out = tmp_path / 'out'
    submit, _ = _submitter(tmp_path)
    pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                    submitter=submit, extractor=_extractor(tmp_path),
                    screening_fn=_screen_pass, dry_run=False, approved=True,
                    approval_token=contract['contract_sha256'])
    receipt_path = out / 'ACT-P-receipt.json'
    receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
    receipt['load_model'] = 'some_other_model'
    receipt_path.write_text(json.dumps(receipt), encoding='utf-8')
    with pytest.raises(pilot.StateReceiptError, match='load_model'):
        pilot.load_state_receipt(receipt_path, contract, 'ACT-P',
                                 state_path=out / 'ACT-P-state.npz')
