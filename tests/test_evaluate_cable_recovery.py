import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
import evaluate_cable_recovery as ev
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_case.json').read_text(encoding='utf-8'))


def _single_geometry(tmp_path):
    deck = sc.parse_deck(FIXTURE)
    part = deck.parts['MEMBRANE']
    labels = sorted(part['nodes'])
    xyz = np.asarray([deck.instance_point('MEMBRANE-1', label) for label in labels],
                     dtype=float)
    conn = [tuple(int(v) for v in row)
            for _, etype, row in part['elements'] if etype == 'S8R5']
    path = tmp_path / 'single.npz'
    np.savez_compressed(
        path, node_labels=np.asarray(labels, dtype=np.int64), node_xyz_m=xyz,
        connectivity_S8R5=np.asarray(conn, dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    return path, np.asarray(labels, dtype=np.int64), xyz


def _two_element_geometry(tmp_path):
    coords = np.asarray([
        [0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0],
        [1.5, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.5, 0.0],
        [2.0, 1.0, 0.0], [1.5, 1.0, 0.0], [1.0, 1.0, 0.0],
        [0.5, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 0.0],
        [1.0, 0.5, 0.0],
    ], dtype=float)
    labels = np.arange(1, 14, dtype=np.int64)
    conn = np.asarray([[1, 3, 9, 11, 2, 13, 10, 12],
                       [3, 5, 7, 9, 4, 6, 8, 13]], dtype=np.int64)
    path = tmp_path / 'two.npz'
    np.savez_compressed(
        path, node_labels=labels, node_xyz_m=coords,
        connectivity_S8R5=conn,
        element_labels_S8R5=np.asarray([1, 2], dtype=np.int64),
        face_sign_S8R5=np.asarray([1, 1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    return path, labels, coords


def _one_element_two_by_one(tmp_path):
    coords = np.asarray([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0],
        [2.0, 0.5, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0], [0.0, 0.5, 0.0],
    ], dtype=float)
    labels = np.arange(1, 9, dtype=np.int64)
    path = tmp_path / 'one2x1.npz'
    np.savez_compressed(
        path, node_labels=labels, node_xyz_m=coords,
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    return path, labels, coords


def _state(tmp_path, labels, u, step='Step-ACT-N', name='state.npz', extra=None):
    payload = {'labels__MEMBRANE-1': np.asarray(labels, dtype=np.int64),
               'terminal__%s__MEMBRANE-1__U' % step: np.asarray(u, dtype=float)}
    if extra:
        payload.update(extra)
    path = tmp_path / name
    np.savez_compressed(path, **payload)
    return path


def _contract(tmp_path):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    path = tmp_path / 'contract.json'
    cac.write_json(path, contract)
    return path, contract


def test_identical_state_has_zero_error(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    state = _state(tmp_path, labels, np.zeros((len(labels), 3)))
    result = ev.shape_error(geometry, state, state, 'Step-ACT-N', 'Step-ACT-N')
    assert result['rms_m'] == 0.0
    assert result['max_abs_m'] == 0.0
    assert result['area_m2'] == pytest.approx(1.0)


def test_uniform_normal_offset_is_reproduced_on_two_meshes(tmp_path):
    single, labels, coords = _single_geometry(tmp_path)
    two, two_labels, two_coords = _two_element_geometry(tmp_path)
    one2x1, one_labels, one_coords = _one_element_two_by_one(tmp_path)
    ref_single = _state(tmp_path, labels, np.zeros((len(labels), 3)), name='ref-single.npz')
    cur_single = _state(tmp_path, labels, np.tile([0.0, 0.0, 0.01], (len(labels), 1)),
                        name='cur-single.npz')
    ref_two = _state(tmp_path, two_labels, np.zeros((len(two_labels), 3)), name='ref-two.npz')
    cur_two = _state(tmp_path, two_labels, np.tile([0.0, 0.0, 0.01], (len(two_labels), 1)),
                     name='cur-two.npz')
    ref_one = _state(tmp_path, one_labels, np.zeros((len(one_labels), 3)), name='ref-one.npz')
    cur_one = _state(tmp_path, one_labels, np.tile([0.0, 0.0, 0.01], (len(one_labels), 1)),
                     name='cur-one.npz')
    assert ev.shape_error(single, ref_single, cur_single, 'Step-ACT-N',
                          'Step-ACT-N')['rms_m'] == pytest.approx(0.01)
    assert ev.shape_error(two, ref_two, cur_two, 'Step-ACT-N',
                          'Step-ACT-N')['rms_m'] == pytest.approx(0.01)
    assert ev.shape_error(one2x1, ref_one, cur_one, 'Step-ACT-N',
                          'Step-ACT-N')['rms_m'] == pytest.approx(0.01)


def test_node_order_permutation_is_irrelevant(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    u = np.zeros((len(labels), 3))
    u[:, 2] = np.linspace(0.0, 0.01, len(labels))
    ref = _state(tmp_path, labels, np.zeros_like(u), name='ref.npz')
    cur = _state(tmp_path, labels, u, name='cur.npz')
    order = np.arange(len(labels))[::-1]
    permuted = _state(tmp_path, labels[order], u[order], name='permuted.npz')
    a = ev.shape_error(geometry, ref, cur, 'Step-ACT-N', 'Step-ACT-N')
    b = ev.shape_error(geometry, ref, permuted, 'Step-ACT-N', 'Step-ACT-N')
    assert a['rms_m'] == pytest.approx(b['rms_m'])
    assert a['max_abs_m'] == pytest.approx(b['max_abs_m'])


def test_missing_and_duplicate_state_labels_are_rejected(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    ref = _state(tmp_path, labels, np.zeros((len(labels), 3)), name='ref.npz')
    duplicate = _state(tmp_path, np.r_[labels[:-1], labels[0]],
                       np.zeros((len(labels), 3)), name='dup.npz')
    with pytest.raises(ev.EvaluationError, match='duplicated'):
        ev.shape_error(geometry, ref, duplicate, 'Step-ACT-N', 'Step-ACT-N')
    missing = _state(tmp_path, labels[:-1], np.zeros((len(labels) - 1, 3)),
                     name='missing.npz')
    with pytest.raises(ev.EvaluationError, match='labels differ'):
        ev.shape_error(geometry, ref, missing, 'Step-ACT-N', 'Step-ACT-N')


def test_tilt_is_reported_without_best_fit_alignment(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    ref = _state(tmp_path, labels, np.zeros((len(labels), 3)), name='ref.npz')
    u = np.zeros((len(labels), 3))
    u[:, 2] = 0.1 * coords[:, 0]
    cur = _state(tmp_path, labels, u, name='tilted.npz')
    shape = ev.shape_error(geometry, ref, cur, 'Step-ACT-N', 'Step-ACT-N')
    tilt = ev.global_tilt(geometry, cur, 'Step-ACT-N')
    assert shape['rms_m'] > 0.0
    assert tilt['tilt_deg'] > 0.0
    assert tilt['note'].startswith('fixed-direction')


def test_patch_stress_selection_and_missing_field(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    state = _state(tmp_path, labels, np.zeros((len(labels), 3)), extra={
        'terminal__Step-ACT-N__MEMBRANE-1__S__values': np.asarray([[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]]),
        'terminal__Step-ACT-N__MEMBRANE-1__S__element_labels': np.asarray([1], dtype=np.int64),
        'terminal__Step-ACT-N__MEMBRANE-1__S__integration_points': np.asarray([1], dtype=np.int64),
    })
    _, contract = _contract(tmp_path)
    result = ev.patch_stress_metrics(state, 'Step-ACT-N', contract, FIXTURE,
                                     labels.tolist(), patch_rule='all')
    assert result['available'] is True
    assert result['element_count'] == 1
    assert result['components']['S11']['max'] == 1.0
    assert result['components']['S12']['max'] == 4.0
    any_result = ev.patch_stress_metrics(state, 'Step-ACT-N', contract, FIXTURE,
                                         [2, 4, 6], patch_rule='any')
    assert any_result['available'] is True
    all_result = ev.patch_stress_metrics(state, 'Step-ACT-N', contract, FIXTURE,
                                         [2, 4, 6], patch_rule='all')
    assert all_result['available'] is False
    missing = _state(tmp_path, labels, np.zeros((len(labels), 3)), name='missing-s.npz')
    missing_result = ev.patch_stress_metrics(missing, 'Step-ACT-N', contract, FIXTURE,
                                             labels.tolist())
    assert missing_result['available'] is False


def test_cable_metrics_use_per_instance_area_and_report_path_limit(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    state = _state(tmp_path, labels, np.zeros((len(labels), 3)), extra={
        'terminal__Step-ACT-N__Inst_Cable_Left__S__values': np.asarray([[100e6, 0, 0, 0, 0, 0]]),
        'terminal__Step-ACT-N__Inst_Cable_Left__S__element_labels': np.asarray([1], dtype=np.int64),
        'terminal__Step-ACT-N__Inst_Cable_Left__S__integration_points': np.asarray([1], dtype=np.int64),
        'terminal__Step-ACT-N__Inst_Cable_CL__S__values': np.asarray([[50e6, 0, 0, 0, 0, 0]]),
        'terminal__Step-ACT-N__Inst_Cable_CL__S__element_labels': np.asarray([1], dtype=np.int64),
        'terminal__Step-ACT-N__Inst_Cable_CL__S__integration_points': np.asarray([1], dtype=np.int64),
    })
    _, contract = _contract(tmp_path)
    result = ev.cable_metrics(state, 'Step-ACT-N', contract, FIXTURE, tension_margin_N=10.0)
    left = result['Inst_Cable_Left']
    assert left['available'] is True
    assert left['area_m2'] == pytest.approx(7.85398e-07)
    assert left['axial_force_N']['max'] == pytest.approx(78.5398)
    assert left['min_margin_N'] == pytest.approx(68.5398)
    assert left['path_max_status'] == 'unavailable'
    assert result['Inst_Cable_CL']['axial_force_N']['max'] == pytest.approx(39.2699)


def test_compare_states_reports_h_vs_d_without_alignment(tmp_path):
    geometry, labels, coords = _single_geometry(tmp_path)
    ref = _state(tmp_path, labels, np.zeros((len(labels), 3)), name='ref.npz')
    small = np.zeros((len(labels), 3))
    small[:, 2] = 0.001
    large = np.zeros((len(labels), 3))
    large[:, 2] = 0.01
    h = _state(tmp_path, labels, small, step='Step-ACT-H', name='h.npz')
    d = _state(tmp_path, labels, large, step='Step-ACT-D', name='d.npz')
    _, contract = _contract(tmp_path)
    result = ev.compare_states(geometry, ref, 'Step-ACT-N',
                               {'ACT-H': h, 'ACT-D': d}, contract, FIXTURE,
                               patch_nodes=labels.tolist(), patch_rule='all')
    assert result['states']['ACT-H']['shape']['rms_m'] == pytest.approx(0.001)
    assert result['states']['ACT-D']['shape']['rms_m'] == pytest.approx(0.01)
    assert result['comparisons']['h_vs_d']['abs_difference_m'] == pytest.approx(0.009)
    assert 'not a statistical error bound' in result['comparisons']['h_vs_d']['note']
