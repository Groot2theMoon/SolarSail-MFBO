import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_fixed_traction_case.json')
                  .read_text(encoding='utf-8'))


def _build(case=None):
    return cac.build_contract(FIXTURE, copy.deepcopy(case or CASE))


def test_v2_contract_freezes_traction_and_stage_policies():
    contract = _build()
    assert contract['schema'] == cac.SCHEMA_V2
    assert contract['load_model'] == cac.LOAD_MODEL_FIXED_TRACTION
    assert 'ray' not in contract and 'convergence' not in contract and 'optics' not in contract
    traction = contract['traction']
    assert traction['magnitude_Pa'] == pytest.approx(8.78372736e-06)
    assert traction['direction_global'] == pytest.approx([0.0, 0.0, -1.0])
    assert traction['reference_point_global'] == pytest.approx([0.0, 0.0, 0.0])
    assert traction['follower'] is False
    assert traction['constant_resultant'] is False
    assert traction['quadrature'] == {'relative_tolerance': 1e-4,
                                      'moment_scale': 'force_times_length'}
    assert traction['surface']['element_labels'] == [1]
    assert traction['surface']['side'] == 'SPOS'
    stages = {stage['id']: stage for stage in contract['stages']}
    assert stages['ACT-N']['kind'] == 'traction'
    assert stages['ACT-N']['load_policy'] == 'fixed_direction_current_area'
    assert stages['ACT-H']['kind'] == 'hold'
    cac.validate_contract(contract)


def test_v2_rejects_srp_fields():
    for key, value in (('ray', [0.0, 0.0, -1.0]),
                       ('convergence', {'r_load_max': 1e-6}),
                       ('optics', {'P_N_per_m2': 1e-6})):
        case = copy.deepcopy(CASE)
        case[key] = value
        with pytest.raises(cac.ActuationContractError, match='must not declare'):
            _build(case)


def _membrane_geometry(path, deck, coords):
    labels = np.asarray(sorted(deck.parts['MEMBRANE']['nodes']), dtype=np.int64)
    np.savez_compressed(
        path, node_labels=labels,
        node_xyz_m=np.asarray(coords, dtype=float),
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8))
    return path


def test_v2_base_geometry_must_match_source_coordinates(tmp_path):
    deck = sc.parse_deck(FIXTURE)
    labels = sorted(deck.parts['MEMBRANE']['nodes'])
    coords = np.asarray([deck.instance_point('MEMBRANE-1', int(label))
                         for label in labels])
    coords[:, 0] *= 2.0
    geometry = _membrane_geometry(tmp_path / 'scaled.npz', deck, coords)
    case = copy.deepcopy(CASE)
    case['base_geometry'] = str(geometry)
    with pytest.raises(cac.ActuationContractError, match='coordinates differ'):
        _build(case)


def test_v2_base_geometry_accepts_instance_transform(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*Instance, name=MEMBRANE-1, part=MEMBRANE\n',
        '*Instance, name=MEMBRANE-1, part=MEMBRANE\n'
        '0., 0., 0., 0., 0., 1., 30.\n', 1)
    source = tmp_path / 'rotated.inp'
    source.write_text(text, encoding='utf-8')
    deck = sc.parse_deck(source)
    labels = sorted(deck.parts['MEMBRANE']['nodes'])
    coords = np.asarray([deck.instance_point('MEMBRANE-1', int(label))
                         for label in labels])
    geometry = _membrane_geometry(tmp_path / 'rotated.npz', deck, coords)
    case = copy.deepcopy(CASE)
    case['base_geometry'] = str(geometry)
    contract = cac.build_contract(source, case)
    assert contract['base_geometry']['sha256'] == sc.sha256_file(geometry)

    original = sc.parse_deck(FIXTURE)
    original_coords = np.asarray([original.instance_point('MEMBRANE-1', int(label))
                                  for label in labels])
    wrong = _membrane_geometry(tmp_path / 'unrotated.npz', original, original_coords)
    case['base_geometry'] = str(wrong)
    with pytest.raises(cac.ActuationContractError, match='coordinates differ'):
        cac.build_contract(source, case)


def test_v2_rejects_invalid_quadrature_contract():
    case = copy.deepcopy(CASE)
    case['traction']['quadrature'] = {'relative_tolerance': 0.0}
    with pytest.raises(cac.ActuationContractError, match='relative_tolerance'):
        _build(case)
    case = copy.deepcopy(CASE)
    case['traction']['quadrature'] = {'moment_scale': 'area'}
    with pytest.raises(cac.ActuationContractError, match='moment_scale'):
        _build(case)


def test_v2_rejects_non_unit_direction():
    case = copy.deepcopy(CASE)
    case['traction']['direction_global'] = [0.0, 0.0, -2.0]
    with pytest.raises(cac.ActuationContractError, match='unit vector'):
        _build(case)


def test_v2_rejects_zero_magnitude_and_follower_variants():
    case = copy.deepcopy(CASE)
    case['traction']['magnitude_Pa'] = 0.0
    with pytest.raises(cac.ActuationContractError, match='positive'):
        _build(case)
    case = copy.deepcopy(CASE)
    case['traction']['follower'] = True
    with pytest.raises(cac.ActuationContractError, match='follower'):
        _build(case)
    case = copy.deepcopy(CASE)
    case['traction']['constant_resultant'] = True
    with pytest.raises(cac.ActuationContractError, match='constant_resultant'):
        _build(case)


def test_v2_rejects_surface_collision_and_wrong_side():
    case = copy.deepcopy(CASE)
    case['traction']['surface_name'] = 'Patch_Nodes_CNS_'
    with pytest.raises(cac.ActuationContractError, match='already exists'):
        _build(case)
    case = copy.deepcopy(CASE)
    case['traction']['surface_side'] = 'BOTH'
    with pytest.raises(cac.ActuationContractError, match='SPOS or SNEG'):
        _build(case)


def test_v2_rejects_srp_stage_kind_or_load_policy():
    case = copy.deepcopy(CASE)
    case['stages'][1]['kind'] = 'srp'
    with pytest.raises(cac.ActuationContractError, match='kind'):
        _build(case)
    case = copy.deepcopy(CASE)
    case['stages'][1]['load_policy'] = 'srp'
    with pytest.raises(cac.ActuationContractError, match='load_policy'):
        _build(case)


def test_v2_digest_tamper_and_extraction_view():
    contract = _build()
    tampered = copy.deepcopy(contract)
    tampered['traction']['magnitude_Pa'] *= 2.0
    with pytest.raises(cac.ActuationContractError, match='digest'):
        cac.validate_contract(tampered)
    view = cac.extraction_contract(contract)
    assert set(view['outer_anchors']) == {
        'CABLE_LEFT_ENDSET', 'CABLE_CL_ENDSET', 'CABLE_CR_ENDSET', 'CABLE_TOP_ENDSET'}
    assert view['removal']['nodes'] == contract['edge_nodes']


def test_v1_rejects_load_model_field():
    case = json.loads((FIXTURES / 'cable_actuation_case.json').read_text(encoding='utf-8'))
    case['load_model'] = cac.LOAD_MODEL_FIXED_TRACTION
    with pytest.raises(cac.ActuationContractError, match='must not declare load_model'):
        cac.build_contract(FIXTURE, case)
