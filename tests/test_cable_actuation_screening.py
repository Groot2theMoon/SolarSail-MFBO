import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
import prepare_cable_actuation_case as prep
import run_cable_actuation_pilot as pilot
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_case.json').read_text(encoding='utf-8'))


def _approved_case():
    case = copy.deepcopy(CASE)
    case['screening'] = {
        'schema': 'fixed-anchor-native-preflight/v1',
        'approved': True,
        'approval_note': 'synthetic approved gates for the executable screening test',
        'force_residual': {'unit': 'N', 'scale': 1.0, 'abs_tolerance': 1e-06},
        'moment_residual': {'unit': 'N*m', 'scale': 1.0, 'abs_tolerance': 1e-06},
        'anchor_displacement': {'unit': 'm', 'abs_tolerance': 1e-06},
        'cable_axial': {'compression_tolerance_N': 0.0, 'tension_margin_N': 0.0,
                        'area_source': 'per-instance solid section',
                        'strain_policy': 'E11 diagnostic only'},
        'energy_ratio': {'numerator': 'ALLSD', 'denominator': 'ALLIE',
                         'region': 'Assembly ASSEMBLY', 'interval': 'step',
                         'min_denominator': 1e-12, 'max_ratio': 0.1},
        'edge_displacement': {'mode': 'report_only', 'abs_max_m': None},
        'vf': {'mode': 'record_only'},
    }
    return case


def _contract(tmp_path, case):
    contract = cac.build_contract(FIXTURE, case)
    path = tmp_path / 'contract.json'
    cac.write_json(path, contract)
    return path, contract


def _screen_state(tmp_path, contract, stage='ACT-P', moving=True, missing_cable=False):
    deck = sc.parse_deck(FIXTURE)
    step = 'Step-%s' % stage
    membrane = sorted(deck.parts['MEMBRANE']['nodes'])
    payload = {
        'labels__MEMBRANE-1': np.asarray(membrane, dtype=np.int64),
        'terminal__%s__MEMBRANE-1__U' % step: np.zeros((len(membrane), 3)),
    }
    totals = cac.effective_totals(contract, stage)
    for target, anchor in contract['anchors'].items():
        instance = anchor['instance'][0]
        label = int(anchor['nodes'][0][1])
        end = next((item for item in contract['ends'] if item['end_set'] == target), None)
        u = np.zeros((1, 3))
        if end is not None and moving:
            u[0] = np.asarray(end['local_frame']['x']) * totals[end['id']]
        xyz = np.asarray(deck.instance_point(instance, label), dtype=float)
        payload['labels__%s' % instance] = np.asarray([label], dtype=np.int64)
        payload['terminal__%s__%s__U' % (step, instance)] = u
        payload['terminal__%s__%s__RF' % (step, instance)] = np.zeros((1, 3))
        payload['terminal__%s__%s__COORD' % (step, instance)] = xyz.reshape(1, 3)
        if missing_cable and end is not None and end['id'] == 'left':
            continue
        payload['terminal__%s__%s__S__values' % (step, instance)] = np.asarray(
            [[100e6, 0.0, 0.0, 0.0, 0.0, 0.0]])
        payload['terminal__%s__%s__S__element_labels' % (step, instance)] = np.asarray([1],
                                                                                      dtype=np.int64)
        payload['terminal__%s__%s__S__integration_points' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
        payload['terminal__%s__%s__E__values' % (step, instance)] = np.asarray(
            [[0.001, 0.0, 0.0, 0.0, 0.0, 0.0]])
        payload['terminal__%s__%s__E__element_labels' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
        payload['terminal__%s__%s__E__integration_points' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
    state = tmp_path / 'screen-state.npz'
    np.savez_compressed(state, **payload)
    meta = {'steps': {step: {'energy': {
        'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                     'Assembly ASSEMBLY__ALLSD': {'value': 0.001}},
        'series': {'Assembly ASSEMBLY__ALLIE': {'time': [0.0, 1.0], 'value': [0.0, 1.0]},
                   'Assembly ASSEMBLY__ALLSD': {'time': [0.0, 1.0], 'value': [0.0, 0.001]}},
    }}}}
    meta_path = tmp_path / 'screen-meta.json'
    meta_path.write_text(json.dumps(meta), encoding='utf-8')
    return state, meta_path


def _prepare_p(tmp_path, contract):
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    deck = tmp_path / 'ACT-P.inp'
    ledger = tmp_path / 'ACT-P-prepare.json'
    prep.prepare_preload(source, contract, deck, ledger)
    return deck, ledger


def _submitter(tmp_path):
    def submit(deck, job):
        native = tmp_path / 'native' / job
        native.mkdir(parents=True)
        (native / (job + '.sta')).write_text('THE ANALYSIS HAS COMPLETED SUCCESSFULLY\n',
                                             encoding='utf-8')
        (native / (job + '.msg')).write_text('', encoding='utf-8')
        (native / (job + '.dat')).write_text('data\n', encoding='utf-8')
        (native / (job + '.odb')).write_bytes(b'odb')
        return native
    return submit


def _state_extractor(labels):
    def extract(job, deck, step):
        state = deck.parent / ('%s-extracted.npz' % job)
        np.savez_compressed(
            state,
            **{'labels__MEMBRANE-1': np.asarray(labels, dtype=np.int64),
               'terminal__%s__MEMBRANE-1__U' % step: np.zeros((len(labels), 3))})
        meta = deck.parent / ('%s-extracted.json' % job)
        meta.write_text(json.dumps({'step': step}), encoding='utf-8')
        return state, meta
    return extract


def _screen_pass(contract, state, meta):
    return {'status': 'pass', 'mechanical_screen_passed': True}


def test_approved_screening_runs_through_default_runner_path(tmp_path):
    contract_path, contract = _contract(tmp_path, _approved_case())
    deck, ledger = _prepare_p(tmp_path, contract)
    state, meta = _screen_state(tmp_path, contract)
    labels = sc.parse_deck(FIXTURE).parts['MEMBRANE']['nodes']
    result = pilot.run_stage(
        contract_path, 'ACT-P', tmp_path / 'out', source=FIXTURE,
        submitter=_submitter(tmp_path),
        extractor=lambda job, deck_path, step: (state, meta),
        dry_run=False, approved=True,
        approval_token=contract['contract_sha256'])
    assert result['status'] == 'completed', result
    receipt = result['receipt']
    assert receipt['mechanical_screen_passed'] is True
    assert receipt['eligible_for_followup'] is True
    assert receipt['screening']['gates']['prescribed_displacement']['max_error_m'] == pytest.approx(0.0)
    assert set(receipt['screening']['gates']['prescribed_displacement']['checks']) == {
        'Inst_Cable_Left/2', 'Inst_Cable_CL/2', 'Inst_Cable_CR/2'}


def test_moving_anchor_is_compared_to_its_prescribed_total(tmp_path):
    contract = cac.build_contract(FIXTURE, _approved_case())
    deck, ledger = _prepare_p(tmp_path, contract)
    state, meta = _screen_state(tmp_path, contract, moving=False)
    result = pilot.pilot_screening(contract, 'ACT-P', deck, state, meta, ledger)
    assert result['status'] == 'fail'
    assert result['mechanical_screen_passed'] is False
    assert result['gates']['prescribed_displacement']['max_error_m'] == pytest.approx(0.002)
    assert any('prescribed anchor total error' in item for item in result['failures'])


def test_unapproved_screening_is_unavailable(tmp_path):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    deck, ledger = _prepare_p(tmp_path, contract)
    state, meta = _screen_state(tmp_path, contract)
    result = pilot.pilot_screening(contract, 'ACT-P', deck, state, meta, ledger)
    assert result['status'] == 'not_evaluated'
    assert result['mechanical_screen_passed'] is False


def test_missing_cable_field_is_unavailable(tmp_path):
    contract = cac.build_contract(FIXTURE, _approved_case())
    deck, ledger = _prepare_p(tmp_path, contract)
    state, meta = _screen_state(tmp_path, contract, missing_cable=True)
    result = pilot.pilot_screening(contract, 'ACT-P', deck, state, meta, ledger)
    assert result['status'] == 'unavailable'
    assert result['coverage']['cable_S']['complete'] is False


def test_extraction_contract_exposes_anchors_edges_and_coupling_refs(tmp_path):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    view = cac.extraction_contract(contract)
    assert set(view['outer_anchors']) == {
        'CABLE_LEFT_ENDSET', 'CABLE_CL_ENDSET', 'CABLE_CR_ENDSET', 'CABLE_TOP_ENDSET'}
    assert view['removal']['nodes'] == contract['edge_nodes']
    assert 'Patch_Coupling' in view['constraints']['coupling_refs']


def test_two_consecutive_srp_trials_are_required(tmp_path):
    case = copy.deepcopy(CASE)
    case['convergence']['consecutive'] = 2
    contract_path, contract = _contract(tmp_path, case)
    labels = np.asarray(sorted(sc.parse_deck(FIXTURE).parts['MEMBRANE']['nodes']),
                        dtype=np.int64)
    extractor = _state_extractor(labels)
    p = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out', source=FIXTURE,
                        submitter=_submitter(tmp_path), extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p
    geometry = tmp_path / 'geometry.npz'
    part = sc.parse_deck(FIXTURE).parts['MEMBRANE']
    np.savez_compressed(
        geometry,
        node_labels=labels,
        node_xyz_m=np.asarray([sc.parse_deck(FIXTURE).instance_point('MEMBRANE-1', int(v))
                               for v in labels]),
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    n = pilot.run_stage(contract_path, 'ACT-N', tmp_path / 'out', geometry=geometry,
                        parent_state=tmp_path / 'out' / 'ACT-P-state.npz',
                        parent_receipt=tmp_path / 'out' / 'ACT-P-receipt.json',
                        submitter=_submitter(tmp_path), extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'completed', n
    assert len(n['trials']) == 2
    assert n['receipt']['trial'] == 2
    ledger = json.loads((tmp_path / 'out' / 'submission-ledger.json').read_text(encoding='utf-8'))
    assert ledger['stage_used']['act_n'] == 2


def test_two_consecutive_trials_stop_at_the_stage_budget(tmp_path):
    case = copy.deepcopy(CASE)
    case['convergence']['consecutive'] = 2
    case['submission_budget'].update({'act_n': 1, 'total': 14})
    contract_path, contract = _contract(tmp_path, case)
    labels = np.asarray(sorted(sc.parse_deck(FIXTURE).parts['MEMBRANE']['nodes']),
                        dtype=np.int64)
    extractor = _state_extractor(labels)
    p = pilot.run_stage(contract_path, 'ACT-P', tmp_path / 'out', source=FIXTURE,
                        submitter=_submitter(tmp_path), extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p
    geometry = tmp_path / 'geometry.npz'
    deck = sc.parse_deck(FIXTURE)
    np.savez_compressed(
        geometry, node_labels=labels,
        node_xyz_m=np.asarray([deck.instance_point('MEMBRANE-1', int(v)) for v in labels]),
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    n = pilot.run_stage(contract_path, 'ACT-N', tmp_path / 'out', geometry=geometry,
                        parent_state=tmp_path / 'out' / 'ACT-P-state.npz',
                        parent_receipt=tmp_path / 'out' / 'ACT-P-receipt.json',
                        submitter=_submitter(tmp_path), extractor=extractor,
                        screening_fn=_screen_pass, dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'budget-exhausted', n
    assert len(n['trials']) == 1
    assert not (tmp_path / 'out' / 'ACT-N-receipt.json').exists()
