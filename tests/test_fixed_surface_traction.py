import json
import math

import numpy as np
import pytest

import fixed_surface_traction as fst
import support_contract as sc


def _square(z_mid=0.0):
    coords = np.asarray([
        [0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0],
        [1.0, 0.5, z_mid], [1.0, 1.0, 0.0], [0.5, 1.0, 0.0],
        [0.0, 1.0, 0.0], [0.0, 0.5, 0.0],
    ], dtype=float)
    nodes = {index + 1: coords[index] for index in range(8)}
    elements = [{'id': 1, 'type': 'S8R5',
                 'labels': (1, 3, 5, 7, 2, 4, 6, 8), 'sign': 1}]
    return nodes, elements


def _rectangle_2x1():
    coords = np.asarray([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0],
        [2.0, 0.5, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0], [0.0, 0.5, 0.0],
    ], dtype=float)
    nodes = {index + 1: coords[index] for index in range(8)}
    elements = [{'id': 1, 'type': 'S8R5',
                 'labels': (1, 3, 5, 7, 2, 4, 6, 8), 'sign': 1}]
    return nodes, elements


def _rotate_z(nodes, degrees):
    angle = math.radians(degrees)
    matrix = np.asarray([[math.cos(angle), -math.sin(angle), 0.0],
                         [math.sin(angle), math.cos(angle), 0.0],
                         [0.0, 0.0, 1.0]])
    return {label: matrix @ np.asarray(value, dtype=float)
            for label, value in nodes.items()}


def test_unit_square_area_force_moment():
    nodes, elements = _square()
    result = fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -1.0])
    assert result['area_current_m2'] == pytest.approx(1.0)
    assert result['force_N'] == pytest.approx([0.0, 0.0, -1.0])
    assert result['area_centroid_m'] == pytest.approx([0.5, 0.5, 0.0])
    assert result['moment_Nm'] == pytest.approx([-0.5, 0.5, 0.0])


def test_rigid_rotation_keeps_global_force_direction():
    nodes, elements = _square()
    rotated = _rotate_z(nodes, 30.0)
    base = fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -1.0])
    turned = fst.evaluate(rotated, elements, [1], 1.0, [0.0, 0.0, -1.0])
    assert turned['area_current_m2'] == pytest.approx(base['area_current_m2'])
    assert turned['force_N'] == pytest.approx([0.0, 0.0, -1.0])
    assert turned['moment_Nm'] != pytest.approx(base['moment_Nm'])


def test_area_doubling_doubles_the_resultant():
    nodes, elements = _rectangle_2x1()
    result = fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -1.0])
    assert result['area_current_m2'] == pytest.approx(2.0)
    assert result['force_N'] == pytest.approx([0.0, 0.0, -2.0])


def test_curved_midside_node_changes_current_area_and_quadrature():
    nodes, elements = _square(z_mid=0.2)
    result = fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -1.0])
    assert result['area_current_m2'] > 1.0
    assert result['force_N'][2] < -1.0
    assert result['quadrature']['area_relative_delta'] > 0.0


def test_quadrature_mismatch_marks_result_unusable_for_screening():
    nodes, elements = _square(z_mid=0.5)
    result = fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -1.0])
    assert result['status'] == 'quadrature-mismatch'
    assert result['screening_usable'] is False
    assert result['quadrature']['usable'] is False
    assert result['quadrature']['area_relative_delta'] > fst.QUADRATURE_RELATIVE_TOLERANCE


def test_u_only_state_requires_frozen_base_geometry(tmp_path):
    nodes, elements = _square()
    coord = np.asarray([nodes[index + 1] for index in range(8)])
    geometry = tmp_path / 'geometry.npz'
    np.savez_compressed(
        geometry, node_labels=np.asarray(range(1, 9), dtype=np.int64),
        node_xyz_m=coord,
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    state = tmp_path / 'state.npz'
    np.savez_compressed(
        state, **{'labels__MEMBRANE-1': np.asarray(range(1, 9), dtype=np.int64),
                  'terminal__Step-ACT-N__MEMBRANE-1__U': np.zeros((8, 3))})
    contract = {
        'membrane': {'instance': 'MEMBRANE-1'},
        'load_model': fst.LOAD_MODEL,
        'traction': {
            'magnitude_Pa': 1.0,
            'direction_global': [0.0, 0.0, -1.0],
            'reference_point_global': [0.0, 0.0, 0.0],
            'surface': {'element_labels': [1]},
        },
    }
    with pytest.raises(fst.TractionError, match='frozen base_geometry'):
        fst.evaluate_state(geometry, state, contract, 'Step-ACT-N')


def test_u_only_state_accepts_matching_frozen_base_geometry(tmp_path):
    nodes, _ = _square()
    coord = np.asarray([nodes[index + 1] for index in range(8)])
    geometry = tmp_path / 'geometry.npz'
    np.savez_compressed(
        geometry, node_labels=np.asarray(range(1, 9), dtype=np.int64),
        node_xyz_m=coord,
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    state = tmp_path / 'state.npz'
    np.savez_compressed(
        state, **{'labels__MEMBRANE-1': np.asarray(range(1, 9), dtype=np.int64),
                  'terminal__Step-ACT-N__MEMBRANE-1__U': np.zeros((8, 3))})
    contract = {
        'membrane': {'instance': 'MEMBRANE-1'},
        'load_model': fst.LOAD_MODEL,
        'base_geometry': {'path': str(geometry), 'sha256': sc.sha256_file(geometry)},
        'traction': {
            'magnitude_Pa': 1.0,
            'direction_global': [0.0, 0.0, -1.0],
            'reference_point_global': [0.0, 0.0, 0.0],
            'surface': {'element_labels': [1]},
        },
    }
    result = fst.evaluate_state(geometry, state, contract, 'Step-ACT-N')
    assert result['coordinate_source'] == 'base+U'
    assert result['status'] == 'ok'
    assert result['area_current_m2'] == pytest.approx(1.0)


def test_quadrature_records_absolute_moment_error(tmp_path):
    nodes, elements = _square()
    result = fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -1.0])
    quadrature = result['quadrature']
    assert quadrature['moment_absolute_delta_Nm'] >= 0.0
    assert quadrature['moment_scale_Nm'] > 0.0
    assert quadrature['moment_relative_delta'] is not None
    assert quadrature['moment_force_length_scale_Nm'] == pytest.approx(1.0)


def test_non_unit_direction_and_zero_magnitude_are_rejected():
    nodes, elements = _square()
    with pytest.raises(fst.TractionError, match='unit vector'):
        fst.evaluate(nodes, elements, [1], 1.0, [0.0, 0.0, -2.0])
    with pytest.raises(fst.TractionError, match='positive'):
        fst.evaluate(nodes, elements, [1], 0.0, [0.0, 0.0, -1.0])


def test_missing_duplicate_and_unknown_surface_membership_are_rejected():
    nodes, elements = _square()
    with pytest.raises(fst.TractionError, match='empty'):
        fst.evaluate(nodes, elements, [], 1.0, [0.0, 0.0, -1.0])
    with pytest.raises(fst.TractionError, match='membership differs'):
        fst.evaluate(nodes, elements, [1, 2], 1.0, [0.0, 0.0, -1.0])
    duplicate = [elements[0], dict(elements[0])]
    with pytest.raises(fst.TractionError, match='duplicate element'):
        fst.evaluate(nodes, duplicate, [1], 1.0, [0.0, 0.0, -1.0])
    with pytest.raises(fst.TractionError, match='missing node'):
        fst.evaluate({1: [0.0, 0.0, 0.0]}, elements, [1], 1.0, [0.0, 0.0, -1.0])


def test_state_integration_uses_current_coordinates(tmp_path):
    nodes, elements = _square()
    coord = np.asarray([nodes[index + 1] for index in range(8)])
    geometry = tmp_path / 'geometry.npz'
    np.savez_compressed(
        geometry, node_labels=np.asarray(range(1, 9), dtype=np.int64),
        node_xyz_m=coord,
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    state = tmp_path / 'state.npz'
    np.savez_compressed(
        state, **{'labels__MEMBRANE-1': np.asarray(range(1, 9), dtype=np.int64),
                  'terminal__Step-ACT-N__MEMBRANE-1__COORD': coord})
    contract = {
        'membrane': {'instance': 'MEMBRANE-1'},
        'load_model': fst.LOAD_MODEL,
        'traction': {
            'magnitude_Pa': 1.0,
            'direction_global': [0.0, 0.0, -1.0],
            'reference_point_global': [0.0, 0.0, 0.0],
            'surface': {'element_labels': [1]},
        },
    }
    result = fst.evaluate_state(geometry, state, contract, 'Step-ACT-N')
    assert result['area_current_m2'] == pytest.approx(1.0)
    assert result['force_N'] == pytest.approx([0.0, 0.0, -1.0])
    assert result['coordinate_source'] == 'COORD'
