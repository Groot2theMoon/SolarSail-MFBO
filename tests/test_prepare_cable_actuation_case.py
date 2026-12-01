import copy
import json

import numpy as np
import pytest

import cable_actuation_contract as cac
import prepare_cable_actuation_case as prep
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'cable_actuation_fixture.inp'
CASE = json.loads((FIXTURES / 'cable_actuation_case.json').read_text(encoding='utf-8'))


def _contract(case=None):
    return cac.build_contract(FIXTURE, copy.deepcopy(case or CASE))


def _geometry(tmp_path, source=FIXTURE, name='geometry.npz'):
    deck = sc.parse_deck(source)
    part = deck.parts['MEMBRANE']
    labels = sorted(part['nodes'])
    xyz = np.asarray([deck.instance_point('MEMBRANE-1', label) for label in labels],
                     dtype=float)
    conn = [tuple(int(v) for v in row)
            for _, etype, row in part['elements'] if etype == 'S8R5']
    path = tmp_path / name
    np.savez_compressed(
        path,
        node_labels=np.asarray(labels, dtype=np.int64),
        node_xyz_m=xyz,
        connectivity_S8R5=np.asarray(conn, dtype=np.int64),
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        connectivity_STRI65=np.empty((0, 6), dtype=np.int64),
        element_labels_STRI65=np.empty((0,), dtype=np.int64),
        face_sign_STRI65=np.empty((0,), dtype=np.int8),
    )
    return path


def _prepare_all(tmp_path, contract, geometry=True):
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    return prep.prepare_all(source, contract, tmp_path / 'out',
                            _geometry(tmp_path) if geometry else None)


def test_preload_removes_only_actuated_stress_and_inserts_axes(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    result = prep.prepare_preload(source, contract, tmp_path / 'ACT-P.inp',
                                  tmp_path / 'ACT-P-prepare.json')
    assert result['stage'] == 'ACT-P'
    deck = sc.parse_deck(tmp_path / 'ACT-P.inp')
    assert deck.steps == ['Step-GlobalTension', 'Step-ACT-P']
    assert len(deck.transforms) == 3
    transform_sets = {block.params['nset'] for block in deck.transforms}
    assert transform_sets == {'CABLE_LEFT_ENDSET', 'CABLE_CL_ENDSET', 'CABLE_CR_ENDSET'}
    assert not any(block.name == 'cload' for block in deck.blocks)
    stress = cac.initial_stress_rows(deck)
    assert {row['target'] for row in stress} == {'MEMBRANE-1.All_Elem',
                                                 'Inst_Cable_Top.All_Elem'}
    validation = cac.validate_stage_deck(tmp_path / 'ACT-P.inp', contract, 'ACT-P')
    assert validation['effective_totals_m'] == pytest.approx(
        {'left': 0.002, 'cl': 0.001, 'cr': 0.001})
    assert source.read_bytes() == FIXTURE.read_bytes()


def test_preload_refuses_to_overwrite(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    out = tmp_path / 'ACT-P.inp'
    prep.prepare_preload(source, contract, out)
    with pytest.raises(FileExistsError):
        prep.prepare_preload(source, contract, out)


def test_srp_stage_preserves_parent_prefix_and_writes_cload(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    geometry = _geometry(tmp_path)
    p_result = prep.prepare_preload(source, contract, tmp_path / 'ACT-P.inp')
    n_result = prep.prepare_stage(tmp_path / 'ACT-P.inp', geometry, contract, 'ACT-N',
                                  tmp_path / 'ACT-N.inp')
    parent_text = (tmp_path / 'ACT-P.inp').read_text(encoding='utf-8')
    child_text = (tmp_path / 'ACT-N.inp').read_text(encoding='utf-8')
    assert child_text.startswith(parent_text)
    deck = sc.parse_deck(tmp_path / 'ACT-N.inp')
    assert deck.steps == ['Step-GlobalTension', 'Step-ACT-P', 'Step-ACT-N']
    cload = [block for block in deck.blocks if block.name == 'cload']
    assert len(cload) == 1
    assert cload[0].params.get('op', '').lower() == 'new'
    assert n_result['loads']['dof_lines'] > 0
    validation = cac.validate_stage_deck(tmp_path / 'ACT-N.inp', contract, 'ACT-N')
    assert validation['changed_ends'] == []
    assert p_result['output']['sha256'] != n_result['output']['sha256']


def test_branch_stages_change_only_the_declared_ends(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    geometry = _geometry(tmp_path)
    prep.prepare_all(source, contract, tmp_path / 'out', geometry)
    out = tmp_path / 'out'
    h = sc.parse_deck(out / 'ACT-H.inp')
    d = sc.parse_deck(out / 'ACT-D.inp')
    c = sc.parse_deck(out / 'ACT-C.inp')
    h_step = [r for r in h.boundaries if r.scope == 'Step-ACT-H']
    d_step = [r for r in d.boundaries if r.scope == 'Step-ACT-D']
    c_step = [r for r in c.boundaries if r.scope == 'Step-ACT-C']
    assert h_step == []
    assert len(d_step) == 1 and d_step[0].rows[0].target == 'CABLE_LEFT_ENDSET'
    assert {row.target for r in c_step for row in r.rows} == {
        'CABLE_CL_ENDSET', 'CABLE_CR_ENDSET'}
    assert cac.effective_totals(contract, 'ACT-H') == pytest.approx(
        {'left': 0.002, 'cl': 0.001, 'cr': 0.001})
    assert cac.effective_totals(contract, 'ACT-D') == pytest.approx(
        {'left': -0.001, 'cl': 0.001, 'cr': 0.001})
    assert cac.effective_totals(contract, 'ACT-C') == pytest.approx(
        {'left': -0.001, 'cl': 0.0015, 'cr': 0.0015})
    for stage in ('ACT-H', 'ACT-D', 'ACT-C'):
        cac.validate_stage_deck(out / ('%s.inp' % stage), contract, stage)


def test_zero_increment_keeps_the_same_total_and_is_explicit(tmp_path):
    case = copy.deepcopy(CASE)
    case['stages'][3]['boundary_totals'] = {'left': {'total_m': 0.002}}
    contract = _contract(case)
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    geometry = _geometry(tmp_path)
    prep.prepare_all(source, contract, tmp_path / 'out', geometry)
    deck = sc.parse_deck(tmp_path / 'out' / 'ACT-D.inp')
    rows = [row for record in deck.boundaries if record.scope == 'Step-ACT-D'
            for row in record.rows]
    assert len(rows) == 1
    assert rows[0].target == 'CABLE_LEFT_ENDSET'
    assert rows[0].value == pytest.approx(0.002)
    assert cac.effective_totals(contract, 'ACT-D')['left'] == pytest.approx(0.002)
    cac.validate_stage_deck(tmp_path / 'out' / 'ACT-D.inp', contract, 'ACT-D')


def test_wrong_parent_stage_is_rejected(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    geometry = _geometry(tmp_path)
    prep.prepare_preload(source, contract, tmp_path / 'ACT-P.inp')
    with pytest.raises(prep.PrepareError, match='parent step list'):
        prep.prepare_stage(tmp_path / 'ACT-P.inp', geometry, contract, 'ACT-D',
                           tmp_path / 'ACT-D.inp')


def test_geometry_label_mismatch_is_rejected(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    geometry = _geometry(tmp_path)
    z = np.load(geometry)
    payload = {key: z[key] for key in z.files}
    payload['node_labels'] = payload['node_labels'] + 1000
    bad = tmp_path / 'bad-geometry.npz'
    np.savez_compressed(bad, **payload)
    prep.prepare_preload(source, contract, tmp_path / 'ACT-P.inp')
    with pytest.raises(prep.PrepareError, match='labels differ'):
        prep.prepare_stage(tmp_path / 'ACT-P.inp', bad, contract, 'ACT-N',
                           tmp_path / 'ACT-N.inp')


def test_tampered_stage_deck_is_rejected(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    geometry = _geometry(tmp_path)
    prep.prepare_all(source, contract, tmp_path / 'out', geometry)
    path = tmp_path / 'out' / 'ACT-D.inp'
    text = path.read_text(encoding='utf-8').replace(
        'CABLE_LEFT_ENDSET, 1, 1, -1.000000000000e-03',
        'CABLE_LEFT_ENDSET, 1, 1, -2.000000000000e-03')
    path.write_text(text, encoding='utf-8')
    with pytest.raises(cac.ActuationContractError):
        cac.validate_stage_deck(path, contract, 'ACT-D')


def test_prepare_all_without_geometry_is_preload_only(tmp_path):
    contract = _contract()
    source = tmp_path / 'source.inp'
    source.write_bytes(FIXTURE.read_bytes())
    result = prep.prepare_all(source, contract, tmp_path / 'out', None)
    assert result['status'].startswith('preload-only')
    assert (tmp_path / 'out' / 'ACT-P.inp').exists()
    assert not (tmp_path / 'out' / 'ACT-N.inp').exists()
