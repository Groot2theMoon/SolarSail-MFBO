import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_case.json').read_text(encoding='utf-8'))


def _build(source=FIXTURE, case=None):
    return cac.build_contract(source, copy.deepcopy(case or CASE))


def _write_case(tmp_path, case):
    path = tmp_path / 'case.json'
    path.write_text(json.dumps(case), encoding='utf-8')
    return path


def test_contract_freezes_axes_and_removes_only_actuated_cable_stress():
    contract = _build()
    assert contract['support_model'] == cac.SUPPORT_MODEL
    ends = {end['id']: end for end in contract['ends']}
    assert set(ends) == {'left', 'cl', 'cr'}
    assert ends['left']['role'] == 'defect'
    assert ends['left']['axis_end_minus_start'] == pytest.approx([-1.0, 0.0, 0.0])
    assert ends['cl']['axis_end_minus_start'] == pytest.approx([0.0, 1.0, 0.0])
    assert ends['cr']['axis_end_minus_start'] == pytest.approx([1.0, 0.0, 0.0])
    for end in ends.values():
        frame = np.asarray([end['local_frame']['x'], end['local_frame']['y'],
                            end['local_frame']['z']])
        assert np.allclose(frame @ frame.T, np.eye(3), atol=1e-12)
        assert np.isclose(np.linalg.det(frame), 1.0)
    removed = {row['target'] for row in contract['initial_stress']['removed_rows']}
    retained = {row['target'] for row in contract['initial_stress']['retained_rows']}
    assert removed == {'Inst_Cable_Left.All_Elem', 'Inst_Cable_CL.All_Elem',
                       'Inst_Cable_CR.All_Elem'}
    assert retained == {'MEMBRANE-1.All_Elem', 'Inst_Cable_Top.All_Elem'}
    assert contract['native_submission_approved'] is False
    assert contract['screening']['approved'] is False
    assert contract['submission_budget']['total'] == 19


def test_effective_totals_follow_branch_graph():
    contract = _build()
    assert cac.effective_totals(contract, 'ACT-P') == pytest.approx(
        {'left': 0.002, 'cl': 0.001, 'cr': 0.001})
    assert cac.effective_totals(contract, 'ACT-N') == pytest.approx(
        {'left': 0.002, 'cl': 0.001, 'cr': 0.001})
    assert cac.effective_totals(contract, 'ACT-H') == pytest.approx(
        {'left': 0.002, 'cl': 0.001, 'cr': 0.001})
    assert cac.effective_totals(contract, 'ACT-D') == pytest.approx(
        {'left': -0.001, 'cl': 0.001, 'cr': 0.001})
    assert cac.effective_totals(contract, 'ACT-C') == pytest.approx(
        {'left': -0.001, 'cl': 0.0015, 'cr': 0.0015})
    assert cac.changed_ends(contract, 'ACT-N') == []
    assert cac.changed_ends(contract, 'ACT-D') == ['left']


def test_contract_roundtrip_and_digest_tamper_detected():
    contract = _build()
    cac.validate_contract(contract)
    tampered = copy.deepcopy(contract)
    tampered['ends'][0]['node_label'] += 1
    with pytest.raises(cac.ActuationContractError, match='digest'):
        cac.validate_contract(tampered)


def test_nonzero_base_end_value_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        'CABLE_LEFT_ENDSET, 1, 6',
        'CABLE_LEFT_ENDSET, 1, 1, 0.1\nCABLE_LEFT_ENDSET, 2, 6')
    source = tmp_path / 'nonzero.inp'
    source.write_text(text, encoding='utf-8')
    with pytest.raises(cac.ActuationContractError, match='non-zero base value'):
        _build(source)


def test_missing_base_dof_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        'CABLE_LEFT_ENDSET, 1, 6', 'CABLE_LEFT_ENDSET, 1, 5')
    source = tmp_path / 'missing.inp'
    source.write_text(text, encoding='utf-8')
    with pytest.raises(cac.ActuationContractError, match='not fixed'):
        _build(source)


def test_unknown_stage_is_rejected():
    case = copy.deepcopy(CASE)
    case['stages'][1]['id'] = 'ACT-X'
    with pytest.raises(cac.ActuationContractError, match='unknown stage id'):
        _build(case=case)


def test_relative_increment_is_rejected():
    case = copy.deepcopy(CASE)
    case['stages'][3]['boundary_totals'] = {'left': {'delta_m': -0.003}}
    with pytest.raises(cac.ActuationContractError, match='only absolute total_m'):
        _build(case=case)


def test_defect_stage_must_change_the_defect_end():
    case = copy.deepcopy(CASE)
    case['stages'][3]['boundary_totals'] = {'cl': {'total_m': 0.0}}
    with pytest.raises(cac.ActuationContractError, match='defect-role'):
        _build(case=case)


def test_recovery_stage_must_change_only_recovery_ends():
    case = copy.deepcopy(CASE)
    case['stages'][4]['boundary_totals'] = {'left': {'total_m': -0.0005}}
    with pytest.raises(cac.ActuationContractError, match='recovery-role'):
        _build(case=case)


def test_amplitude_is_rejected_for_this_preparation():
    case = copy.deepcopy(CASE)
    case['stages'][0]['amplitude'] = 'AMP-P'
    with pytest.raises(cac.ActuationContractError, match='amplitude'):
        _build(case=case)


def test_budget_sum_mismatch_is_rejected():
    case = copy.deepcopy(CASE)
    case['submission_budget']['total'] = 20
    with pytest.raises(cac.ActuationContractError, match='stage sum'):
        _build(case=case)


def test_native_approval_in_preparation_is_rejected():
    case = copy.deepcopy(CASE)
    case['submission_budget']['native_submission_approved'] = True
    with pytest.raises(cac.ActuationContractError, match='native_submission_approved=false'):
        _build(case=case)


def test_retained_cable_initial_stress_requires_rationale():
    case = copy.deepcopy(CASE)
    case['initial_stress'] = {'policy': 'retain_documented', 'rationale': ''}
    with pytest.raises(cac.ActuationContractError, match='rationale'):
        _build(case=case)


def test_retained_cable_initial_stress_is_recorded_when_documented():
    case = copy.deepcopy(CASE)
    case['initial_stress'] = {'policy': 'retain_documented',
                              'rationale': 'The initial stress is the documented membrane state.'}
    contract = _build(case=case)
    assert contract['initial_stress']['removed_rows'] == []
    assert len(contract['initial_stress']['retained_rows']) == 5


def test_same_source_and_case_are_deterministic(tmp_path):
    case_path = _write_case(tmp_path, CASE)
    first = _build()
    second = _build(source=FIXTURE, case=json.loads(case_path.read_text(encoding='utf-8')))
    assert first['contract_sha256'] == second['contract_sha256']
