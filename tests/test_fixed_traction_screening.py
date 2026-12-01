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


def _approved_case():
    case = copy.deepcopy(CASE)
    case['screening'] = {
        'schema': 'fixed-anchor-native-preflight/v1',
        'approved': True,
        'approval_note': 'synthetic approved gates for the executable traction screen',
        'force_residual': {'unit': 'N', 'scale': 1.0, 'abs_tolerance': 1e-3},
        'moment_residual': {'unit': 'N*m', 'scale': 1.0, 'abs_tolerance': 1e-3},
        'anchor_displacement': {'unit': 'm', 'abs_tolerance': 1e-6},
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


def _geometry(tmp_path):
    deck = sc.parse_deck(FIXTURE)
    labels = np.asarray(sorted(deck.parts['MEMBRANE']['nodes']), dtype=np.int64)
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


def _state(tmp_path, contract, stage='ACT-N'):
    deck = sc.parse_deck(FIXTURE)
    step = 'Step-%s' % stage
    membrane = sorted(deck.parts['MEMBRANE']['nodes'])
    payload = {
        'labels__MEMBRANE-1': np.asarray(membrane, dtype=np.int64),
        'terminal__%s__MEMBRANE-1__U' % step: np.zeros((len(membrane), 3)),
        'terminal__%s__MEMBRANE-1__COORD' % step: np.asarray(
            [deck.instance_point('MEMBRANE-1', int(label)) for label in membrane]),
    }
    totals = cac.effective_totals(contract, stage)
    for target, anchor in contract['anchors'].items():
        instance = anchor['instance'][0]
        label = int(anchor['nodes'][0][1])
        end = next((item for item in contract['ends'] if item['end_set'] == target), None)
        u = np.zeros((1, 3))
        if end is not None:
            u[0] = np.asarray(end['local_frame']['x']) * totals[end['id']]
        xyz = np.asarray(deck.instance_point(instance, label), dtype=float)
        payload['labels__%s' % instance] = np.asarray([label], dtype=np.int64)
        payload['terminal__%s__%s__U' % (step, instance)] = u
        payload['terminal__%s__%s__RF' % (step, instance)] = np.zeros((1, 3))
        payload['terminal__%s__%s__COORD' % (step, instance)] = xyz.reshape(1, 3)
        payload['terminal__%s__%s__S__values' % (step, instance)] = np.asarray(
            [[100e6, 0.0, 0.0, 0.0, 0.0, 0.0]])
        payload['terminal__%s__%s__S__element_labels' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
        payload['terminal__%s__%s__S__integration_points' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
        payload['terminal__%s__%s__E__values' % (step, instance)] = np.asarray(
            [[0.001, 0.0, 0.0, 0.0, 0.0, 0.0]])
        payload['terminal__%s__%s__E__element_labels' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
        payload['terminal__%s__%s__E__integration_points' % (step, instance)] = np.asarray(
            [1], dtype=np.int64)
    state = tmp_path / ('%s-state.npz' % stage)
    np.savez_compressed(state, **payload)
    meta = {'steps': {step: {'energy': {
        'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                     'Assembly ASSEMBLY__ALLSD': {'value': 0.001}},
        'series': {'Assembly ASSEMBLY__ALLIE': {'time': [0.0, 1.0], 'value': [0.0, 1.0]},
                   'Assembly ASSEMBLY__ALLSD': {'time': [0.0, 1.0], 'value': [0.0, 0.001]}},
    }}}}
    meta_path = tmp_path / ('%s-meta.json' % stage)
    meta_path.write_text(json.dumps(meta), encoding='utf-8')
    return state, meta_path


def _prepared(tmp_path):
    contract = cac.build_contract(FIXTURE, _approved_case())
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    prep.prepare_all(source, contract, tmp_path / 'out', None)
    return contract, tmp_path / 'out'


def test_traction_result_is_passed_to_screening(tmp_path):
    contract, out = _prepared(tmp_path)
    geometry = _geometry(tmp_path)
    state, meta = _state(tmp_path, contract, 'ACT-N')
    traction = fst.evaluate_state(geometry, state, contract, 'Step-ACT-N')
    result = pilot.pilot_screening(contract, 'ACT-N', out / 'ACT-N.inp',
                                   state, meta, out / 'ACT-N-prepare.json',
                                   applied=traction)
    assert result['status'] == 'pass', result
    assert result['mechanical_screen_passed'] is True
    assert result['applied_loads']['force_N'] == pytest.approx(
        [0.0, 0.0, -contract['traction']['magnitude_Pa']])
    assert result['applied_loads']['area_basis'] == 'current'
    assert result['current_area_m2'] == pytest.approx(1.0)
    assert result['traction']['load_model'] == fst.LOAD_MODEL


def test_unusable_quadrature_blocks_screening(tmp_path):
    contract, out = _prepared(tmp_path)
    applied = {
        'force_N': [0.0, 0.0, -contract['traction']['magnitude_Pa']],
        'moment_Nm': [0.0, 0.0, 0.0],
        'status': 'quadrature-mismatch',
        'screening_usable': False,
        'quadrature': {'area_relative_delta': 1e-3, 'usable': False},
        'load_model': fst.LOAD_MODEL,
    }
    result = pilot.pilot_screening(contract, 'ACT-N', out / 'ACT-N.inp',
                                   tmp_path / 'unused.npz', tmp_path / 'unused.json',
                                   out / 'ACT-N-prepare.json', applied=applied)
    assert result['status'] == 'unavailable'
    assert result['mechanical_screen_passed'] is False
    assert 'quadrature' in result['reason']


def test_missing_traction_result_is_unavailable_not_zero(tmp_path):
    contract, out = _prepared(tmp_path)
    state, meta = _state(tmp_path, contract, 'ACT-N')
    result = pilot.pilot_screening(contract, 'ACT-N', out / 'ACT-N.inp',
                                   state, meta, out / 'ACT-N-prepare.json',
                                   applied=None)
    assert result['status'] == 'unavailable'
    assert result['mechanical_screen_passed'] is False
    assert 'traction' in result['reason']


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


def test_runner_default_v2_screening_end_to_end(tmp_path):
    contract = cac.build_contract(FIXTURE, _approved_case())
    contract_path = tmp_path / 'contract.json'
    cac.write_json(contract_path, contract)
    geometry = _geometry(tmp_path)
    p_state, p_meta = _state(tmp_path, contract, 'ACT-P')
    n_state, n_meta = _state(tmp_path, contract, 'ACT-N')
    out = tmp_path / 'out'
    p = pilot.run_stage(contract_path, 'ACT-P', out, source=FIXTURE,
                        submitter=_submitter(tmp_path),
                        extractor=lambda job, deck, step: (p_state, p_meta),
                        dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert p['status'] == 'completed', p['receipt']['screening']
    n = pilot.run_stage(contract_path, 'ACT-N', out, geometry=geometry,
                        parent_state=out / 'ACT-P-state.npz',
                        parent_receipt=out / 'ACT-P-receipt.json',
                        submitter=_submitter(tmp_path),
                        extractor=lambda job, deck, step: (n_state, n_meta),
                        dry_run=False, approved=True,
                        approval_token=contract['contract_sha256'])
    assert n['status'] == 'completed', n
    assert n['receipt']['screening_status'] == 'pass'
    assert n['receipt']['current_area_m2'] == pytest.approx(1.0)
    assert n['receipt']['screening']['applied_loads']['area_basis'] == 'current'


def test_current_area_and_reference_area_are_distinct_fields(tmp_path):
    contract, out = _prepared(tmp_path)
    geometry = _geometry(tmp_path)
    state, meta = _state(tmp_path, contract, 'ACT-N')
    traction = fst.evaluate_state(geometry, state, contract, 'Step-ACT-N')
    result = pilot.pilot_screening(contract, 'ACT-N', out / 'ACT-N.inp',
                                   state, meta, out / 'ACT-N-prepare.json',
                                   applied=traction)
    assert result['current_area_m2'] == pytest.approx(1.0)
    # The shape score keeps its own reference area in the evaluation module;
    # the screening result must not overwrite it with the current area.
    from evaluate_cable_recovery import shape_error
    shape = shape_error(geometry, state, state, 'Step-ACT-N', 'Step-ACT-N')
    assert shape['area_m2'] == pytest.approx(1.0)
    assert 'area_m2' in shape and 'current_area_m2' not in shape
