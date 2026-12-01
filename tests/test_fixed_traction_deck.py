import copy
import json
from pathlib import Path

import pytest

import cable_actuation_contract as cac
import prepare_cable_actuation_case as prep
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_fixed_traction_case.json')
                  .read_text(encoding='utf-8'))


def _prepared(tmp_path):
    tmp_path.mkdir(parents=True, exist_ok=True)
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    out = tmp_path / 'out'
    prep.prepare_all(source, contract, out, None)
    return contract, out


def _load_blocks(deck, step_name):
    inside = False
    blocks = []
    for block in deck.blocks:
        if block.name == 'step' and block.params.get('name') == step_name:
            inside = True
            continue
        if block.name == 'end step' and inside:
            break
        if inside and block.name in ('cload', 'dsload', 'dload'):
            blocks.append(block)
    return blocks


def _rewrite(path, old, new):
    text = path.read_text(encoding='utf-8')
    if old not in text:
        raise AssertionError('tamper target not found: %r' % old[:80])
    path.write_text(text.replace(old, new, 1), encoding='utf-8')


def test_generated_assembly_blocks_are_inside_assembly(tmp_path):
    _, out = _prepared(tmp_path)
    text = (out / 'ACT-P.inp').read_text(encoding='utf-8')
    end_assembly = text.index('*End Assembly')
    first_step = text.index('*Step')
    assert text.index('*Transform, nset=CABLE_LEFT_ENDSET, type=R') < end_assembly
    assert text.index('*Elset, elset=SAIL_LOAD_ELSET') < end_assembly
    assert text.index('*Surface, type=ELEMENT') < end_assembly
    assert end_assembly < first_step
    assert 'type=RECTANGULAR' not in text
    deck = sc.parse_deck(out / 'ACT-P.inp')
    assert set(deck.transform_scopes.values()) == {'assembly'}


def test_parser_rejects_instance_sets_outside_assembly(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*End Assembly',
        '*End Assembly\n*Elset, elset=OUTSIDE, instance=MEMBRANE-1\n1', 1)
    path = tmp_path / 'outside-elset.inp'
    path.write_text(text, encoding='utf-8')
    with pytest.raises(sc.ContractError, match='outside'):
        sc.parse_deck(path)


def test_parser_rejects_model_scope_transform(tmp_path):
    text = FIXTURE.read_text(encoding='utf-8').replace(
        '*End Assembly',
        '*End Assembly\n*Transform, nset=CABLE_LEFT_ENDSET, type=R\n1,0,0,0,1,0', 1)
    path = tmp_path / 'outside-transform.inp'
    path.write_text(text, encoding='utf-8')
    with pytest.raises(sc.ContractError, match='outside part/assembly'):
        sc.parse_deck(path)


def test_transform_type_must_be_cartesian(tmp_path):
    contract, out = _prepared(tmp_path)
    _rewrite(out / 'ACT-N.inp', 'type=R', 'type=C')
    with pytest.raises(cac.ActuationContractError, match='expected R'):
        cac.validate_stage_deck(out / 'ACT-N.inp', contract, 'ACT-N')


def test_transform_set_must_resolve_to_one_end(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-P.inp'
    text = path.read_text(encoding='utf-8')
    marker = '*Nset, nset=CABLE_LEFT_ENDSET, instance=Inst_Cable_Left\n'
    start = text.index(marker) + len(marker)
    end = text.index('\n', start)
    text = text[:end] + ', 1' + text[end:]
    path.write_text(text, encoding='utf-8')
    with pytest.raises(cac.ActuationContractError, match='transform set'):
        cac.validate_stage_deck(path, contract, 'ACT-P')


def test_validation_rejects_duplicate_initial_stress(tmp_path):
    contract, out = _prepared(tmp_path)
    retained = contract['initial_stress']['retained_rows']
    assert retained
    row = retained[0]
    values = ', '.join('%.12e' % float(value) for value in row['values'])
    path = out / 'ACT-C.inp'
    _rewrite(path, '*Step, name=Step-ACT-P',
             '*Initial Conditions, type=STRESS\n%s, %s\n*Step, name=Step-ACT-P'
             % (row['target'], values))
    with pytest.raises(cac.ActuationContractError, match='duplicate initial-stress'):
        cac.validate_stage_deck(path, contract, 'ACT-C')


def test_validation_rechecks_earlier_stage_totals(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-C.inp'
    _rewrite(path, 'CABLE_LEFT_ENDSET, 1, 1, 2.000000000000e-03',
             'CABLE_LEFT_ENDSET, 1, 1, 9.000000000000e-01')
    with pytest.raises(cac.ActuationContractError, match='ACT-P total for left'):
        cac.validate_stage_deck(path, contract, 'ACT-C')


def test_validation_rejects_hidden_hold_boundary(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-H.inp'
    text = path.read_text(encoding='utf-8')
    header = text.index('*Step, name=Step-ACT-H')
    static = text.index('*Static', header)
    text = text[:static] + '*Boundary\nCABLE_LEFT_ENDSET, 1, 1, 5.000000000000e-01\n' + text[static:]
    path.write_text(text, encoding='utf-8')
    with pytest.raises(cac.ActuationContractError, match='ACT-H total for left'):
        cac.validate_stage_deck(path, contract, 'ACT-H')


def test_validation_rejects_readded_actuated_initial_stress(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-C.inp'
    target = contract['initial_stress']['removed_rows'][0]['target']
    _rewrite(path, '*Step, name=Step-ACT-P',
             '*Initial Conditions, type=STRESS\n%s, 9.0e+09, 0., 0.\n*Step, name=Step-ACT-P' % target)
    with pytest.raises(cac.ActuationContractError, match='re-added initial stress'):
        cac.validate_stage_deck(path, contract, 'ACT-C')


def test_v2_single_stage_cli_does_not_require_geometry(tmp_path):
    contract, out = _prepared(tmp_path)
    contract_path = tmp_path / 'contract.json'
    cac.write_json(contract_path, contract)
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    cli_out = tmp_path / 'cli'
    assert prep.main(['--source', str(source), '--contract', str(contract_path),
                      '--outdir', str(cli_out), '--stage', 'ACT-P']) == 0
    assert prep.main(['--contract', str(contract_path), '--outdir', str(cli_out),
                      '--stage', 'ACT-N', '--parent', str(cli_out / 'ACT-P.inp')]) == 0
    assert (cli_out / 'ACT-N.inp').exists()


def test_v2_decks_insert_one_surface_and_dsload_only_in_act_n(tmp_path):
    contract, out = _prepared(tmp_path)
    p = sc.parse_deck(out / 'ACT-P.inp')
    n = sc.parse_deck(out / 'ACT-N.inp')
    h = sc.parse_deck(out / 'ACT-H.inp')
    d = sc.parse_deck(out / 'ACT-D.inp')
    c = sc.parse_deck(out / 'ACT-C.inp')
    assert p.steps == ['Step-GlobalTension', 'Step-ACT-P']
    assert n.steps == ['Step-GlobalTension', 'Step-ACT-P', 'Step-ACT-N']
    surface_blocks = [block for block in p.blocks
                      if block.name == 'surface'
                      and block.params.get('name') == 'SAIL_LOAD_SURFACE']
    assert len(surface_blocks) == 1
    assert surface_blocks[0].params.get('type').lower() == 'element'
    assert surface_blocks[0].data()[0][1].strip() == 'SAIL_LOAD_ELSET, SPOS'
    assert p.assembly_elsets['SAIL_LOAD_ELSET']['labels'] == {1}
    assert _load_blocks(p, 'Step-ACT-P') == []
    dsloads = _load_blocks(n, 'Step-ACT-N')
    assert len(dsloads) == 1
    assert dsloads[0].params.get('op', '').lower() == 'mod'
    assert dsloads[0].params.get('follower', '').lower() == 'no'
    assert dsloads[0].params.get('constant resultant', '').lower() == 'no'
    row = dsloads[0].data()[0][1]
    assert row.startswith('SAIL_LOAD_SURFACE, TRVEC,')
    assert float(row.split(',')[2]) == pytest.approx(contract['traction']['magnitude_Pa'])
    step_block = [block for block in n.blocks
                  if block.name == 'step' and block.params.get('name') == 'Step-ACT-N'][0]
    assert step_block.params.get('amplitude', '').lower() == 'ramp'
    assert _load_blocks(h, 'Step-ACT-H') == []
    assert _load_blocks(d, 'Step-ACT-D') == []
    assert _load_blocks(c, 'Step-ACT-C') == []
    reports = {stage: cac.validate_stage_deck(out / ('%s.inp' % stage), contract, stage)
               for stage in ('ACT-P', 'ACT-N', 'ACT-H', 'ACT-D', 'ACT-C')}
    assert reports['ACT-P']['effective_load'] is None
    for stage in ('ACT-N', 'ACT-H', 'ACT-D', 'ACT-C'):
        effective = reports[stage]['effective_load']
        assert effective['surface'] == 'SAIL_LOAD_SURFACE'
        assert effective['step_defined'] == 'Step-ACT-N'
        assert effective['magnitude_Pa'] == pytest.approx(
            contract['traction']['magnitude_Pa'])
        assert effective['direction_global'] == pytest.approx([0.0, 0.0, -1.0])


@pytest.mark.parametrize('old,new,match', [
    ('follower=NO', 'follower=YES', 'FOLLOWER'),
    ('constant resultant=NO', 'constant resultant=YES', 'CONSTANT RESULTANT'),
    ('SAIL_LOAD_SURFACE, TRVEC,', 'SAIL_LOAD_SURFACE, P,', 'TRVEC'),
    ('SAIL_LOAD_ELSET, SPOS', 'SAIL_LOAD_ELSET, SNEG', 'row must be'),
])
def test_invalid_traction_deck_variants_are_rejected(tmp_path, old, new, match):
    contract, out = _prepared(tmp_path)
    _rewrite(out / 'ACT-N.inp', old, new)
    with pytest.raises(cac.ActuationContractError, match=match):
        cac.validate_stage_deck(out / 'ACT-N.inp', contract, 'ACT-N')


def test_removing_surface_or_dsload_from_inherited_stage_is_rejected(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-H.inp'
    lines = path.read_text(encoding='utf-8').splitlines()
    elset = next(i for i, line in enumerate(lines)
                 if line.startswith('*Elset, elset=SAIL_LOAD_ELSET'))
    surface = next(i for i, line in enumerate(lines)
                   if line.startswith('*Surface, type=ELEMENT, name=SAIL_LOAD_SURFACE'))
    path.write_text('\n'.join(lines[:elset] + lines[surface + 2:]) + '\n', encoding='utf-8')
    with pytest.raises(cac.ActuationContractError, match='load surface'):
        cac.validate_stage_deck(path, contract, 'ACT-H')


def test_adding_dsload_to_inherited_stage_is_rejected(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-H.inp'
    _rewrite(path, '*Step, name=Step-ACT-H, nlgeom=YES, inc=10000\n',
             '*Step, name=Step-ACT-H, nlgeom=YES, inc=10000\n'
             '*Dsload, op=MOD, follower=NO, constant resultant=NO\n'
             'SAIL_LOAD_SURFACE, TRVEC, 8.78372736e-06, 0.0, 0.0, -1.0\n')
    with pytest.raises(cac.ActuationContractError, match='inherit'):
        cac.validate_stage_deck(path, contract, 'ACT-H')


def test_missing_or_duplicate_surface_membership_is_rejected(tmp_path):
    contract, out = _prepared(tmp_path)
    path = out / 'ACT-N.inp'
    _rewrite(path, '*Elset, elset=SAIL_LOAD_ELSET, instance=MEMBRANE-1\n1\n',
             '*Elset, elset=SAIL_LOAD_ELSET, instance=MEMBRANE-1\n')
    with pytest.raises(cac.ActuationContractError, match='membership'):
        cac.validate_stage_deck(path, contract, 'ACT-N')
    contract, out = _prepared(tmp_path / 'second')
    path = out / 'ACT-N.inp'
    _rewrite(path, 'SAIL_LOAD_ELSET, SPOS', 'SAIL_LOAD_ELSET, SPOS\nSAIL_LOAD_ELSET, SPOS')
    with pytest.raises(cac.ActuationContractError, match='exactly one face row'):
        cac.validate_stage_deck(path, contract, 'ACT-N')


def test_v2_prepare_does_not_require_geometry(tmp_path):
    contract = cac.build_contract(FIXTURE, copy.deepcopy(CASE))
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    result = prep.prepare_all(source, contract, tmp_path / 'out', None)
    assert result['status'] == 'prepared'
    assert (tmp_path / 'out' / 'ACT-N.inp').exists()
