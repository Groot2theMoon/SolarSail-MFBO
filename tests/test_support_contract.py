import pytest

import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'fixed_anchor_fixture.inp'


def _copy(tmp_path, text, name='deck.inp'):
    path = tmp_path / name
    path.write_text(text, encoding='utf-8')
    return path


def test_fixture_contract_freezes_sets_and_overlap():
    contract = sc.build_support_contract(FIXTURE, 'FIX')
    assert contract['removal']['node_count'] == 8
    assert contract['perimeter']['node_count'] == 8
    assert contract['removal']['nodes'] == list(range(1, 9))
    assert contract['removal_patch_intersection'] == [['MEMBRANE-1', 2],
                                                      ['MEMBRANE-1', 4],
                                                      ['MEMBRANE-1', 6]]
    assert contract['anchor_removal_intersection'] == []
    assert contract['guards']['removal_subset_of_perimeter'] is True
    assert contract['guards']['removal_anchor_intersection_empty'] is True
    assert contract['guards']['no_spring_or_dashpot'] is True
    assert contract['guards']['membrane_transform_identity'] is True
    stress = {row['target']: row['values']
              for block in contract['initial_stress'] for row in block['rows']}
    assert stress['MEMBRANE-1.All_Elem'] == [500.0, 500.0, 0.0]
    assert stress['Inst_Cable_Top.All_Elem'] == [17100000.0, 0.0, 0.0]


def test_removal_is_identified_by_name_not_every_33_row(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '** Name: BC_Edges_Only_Z Type: Displacement/Rotation',
        '** Name: Some_Other_BC Type: Displacement/Rotation')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='exactly one BC_Edges_Only_Z'):
        sc.build_support_contract(path, 'FIX')


def test_wrong_dof_range_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        'All_Edges_NoClamp, 3, 3\n', 'All_Edges_NoClamp, 3, 4\n')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='DOF range'):
        sc.build_support_contract(path, 'FIX')


def test_wrong_target_set_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        'All_Edges_NoClamp, 3, 3\n', 'Top_Nodes, 3, 3\n')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='target is'):
        sc.build_support_contract(path, 'FIX')


def test_duplicate_removal_record_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*Initial Conditions, type=STRESS\nMEMBRANE-1.All_Elem',
        '** Name: BC_Edges_Only_Z Type: Displacement/Rotation\n'
        '*Boundary\nAll_Edges_NoClamp, 3, 3\n'
        '*Initial Conditions, type=STRESS\nMEMBRANE-1.All_Elem')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='found 2'):
        sc.build_support_contract(path, 'FIX')


def test_step_redeclaration_of_edge_u3_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*Output, field, frequency=10',
        '** Name: Reapplied_Edges Type: Displacement/Rotation\n'
        '*Boundary\nAll_Edges_NoClamp, 3, 3\n'
        '*Output, field, frequency=10')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='redundantly constrained'):
        sc.build_support_contract(path, 'FIX')


def test_unexpected_constraint_keyword_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*End Assembly\n', '*End Assembly\n*Equation\n1, 1, 1.0\n')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='unexpected constraint'):
        sc.build_support_contract(path, 'FIX')


def test_include_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*End Assembly\n', '*End Assembly\n*Include, input=unknown.inp\n')
    path = _copy(tmp_path, text)
    with pytest.raises(sc.ContractError, match='Include'):
        sc.build_support_contract(path, 'FIX')


def test_boundary_op_new_and_amplitude_are_rejected(tmp_path):
    op_new = FIXTURE.read_text(encoding='utf-8').replace(
        '*Boundary\nAll_Edges_NoClamp, 3, 3',
        '*Boundary, op=NEW\nAll_Edges_NoClamp, 3, 3')
    with pytest.raises(sc.ContractError, match='OP='):
        sc.build_support_contract(_copy(tmp_path, op_new, 'opnew.inp'), 'FIX')

    amplitude = FIXTURE.read_text(encoding='utf-8').replace(
        '*Boundary\nAll_Edges_NoClamp, 3, 3',
        '*Boundary, amplitude=AMP\nAll_Edges_NoClamp, 3, 3')
    with pytest.raises(sc.ContractError, match='amplitude'):
        sc.build_support_contract(_copy(tmp_path, amplitude, 'amp.inp'), 'FIX')


def test_duplicate_set_and_unknown_bc_target_are_rejected(tmp_path):
    duplicate = FIXTURE.read_text(encoding='utf-8').replace(
        '*Nset, nset=Top_Nodes, instance=MEMBRANE-1',
        '*Nset, nset=Top_Nodes, instance=MEMBRANE-1\n1, 2, 3\n'
        '*Nset, nset=Top_Nodes, instance=MEMBRANE-1')
    with pytest.raises(sc.ContractError, match='duplicate assembly set'):
        sc.build_support_contract(_copy(tmp_path, duplicate, 'dup.inp'), 'FIX')

    unknown = FIXTURE.read_text(encoding='utf-8').replace(
        'CABLE_TOP_ENDSET, 1, 6', 'NO_SUCH_SET, 1, 6')
    with pytest.raises(sc.ContractError, match='unknown node set'):
        sc.build_support_contract(_copy(tmp_path, unknown, 'unknown.inp'), 'FIX')
