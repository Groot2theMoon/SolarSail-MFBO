import copy
import json

import pytest

import cable_actuation_contract as cac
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
