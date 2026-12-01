import json

import pytest

import derive_fixed_anchor_preload as der
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'fixed_anchor_fixture.inp'


def _derive(tmp_path, source=FIXTURE, case='FIX'):
    out = tmp_path / 'derived.inp'
    ledger = tmp_path / 'derivation.json'
    contract = tmp_path / 'contract.json'
    der.derive(source, case, out, ledger, contract)
    return out, ledger, contract


def test_fixture_derivation_removes_only_named_bc(tmp_path):
    out, ledger_path, contract_path = _derive(tmp_path)
    ledger = json.loads(ledger_path.read_text(encoding='utf-8'))
    assert ledger['verification']['no_direct_edge_u3_in_derived'] is True
    assert ledger['verification']['non_boundary_blocks_identical'] is True
    assert ledger['removal']['removed_node_count'] == 8
    assert len(ledger['diff']['removed_lines']) == 3
    assert ledger['removal']['source_line_range'][1] - ledger['removal']['source_line_range'][0] == 1
    derived = sc.parse_deck(out)
    assert not any(record.name == 'BC_Edges_Only_Z' for record in derived.boundaries)
    # The set definition itself is retained for diagnostics.
    assert 'All_Edges_NoClamp' in derived.assembly_nsets
    # The anchors and coupling/tie remain.
    assert any(record.rows[0].target == 'CABLE_TOP_ENDSET' for record in derived.boundaries)
    assert {coupling['name'] for coupling in derived.couplings} == {'Top_Coupling'}
    assert {tie['name'] for tie in derived.ties} == {'Tie_Top'}
    # The three patch nodes that were also in the edge set are no longer directly U3-fixed.
    contract = sc.build_support_contract(out, 'FIX', require_removal=False,
                                         removal_spec={'nodes': [1, 2, 3, 4, 5, 6, 7, 8],
                                                       'bc_name': 'BC_Edges_Only_Z',
                                                       'target_set': 'All_Edges_NoClamp'})
    ledger = sc.effective_boundary_ledger(derived)
    assert not any(entry['instance'] == 'MEMBRANE-1' and entry['dof'] == 3
                   for entry in ledger)
    assert contract['removal_patch_intersection'] == [['MEMBRANE-1', 2],
                                                      ['MEMBRANE-1', 4],
                                                      ['MEMBRANE-1', 6]]


def test_output_exists_is_rejected(tmp_path):
    out, _, _ = _derive(tmp_path)
    with pytest.raises(FileExistsError):
        der.derive(FIXTURE, 'FIX', out, tmp_path / 'x.json', tmp_path / 'y.json')


def test_wrong_bc_name_is_rejected(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '** Name: BC_Edges_Only_Z Type: Displacement/Rotation',
        '** Name: Other Type: Displacement/Rotation')
    source = tmp_path / 'wrong.inp'
    source.write_text(text, encoding='utf-8')
    with pytest.raises(sc.ContractError):
        der.derive(source, 'FIX', tmp_path / 'out.inp',
                   tmp_path / 'led.json', tmp_path / 'con.json')
