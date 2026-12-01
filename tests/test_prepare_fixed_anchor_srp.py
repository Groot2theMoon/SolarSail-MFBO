import json
from pathlib import Path

import numpy as np
import pytest

import derive_fixed_anchor_preload as der
import prepare_fixed_anchor_srp as prep
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'fixed_anchor_fixture.inp'
RAY = (0.0, 0.0, -1.0)
COORDS = {
    1: (0.0, 0.0, 0.0), 2: (0.5, 0.0, 0.0), 3: (1.0, 0.0, 0.0),
    4: (1.0, 0.5, 0.0), 5: (1.0, 1.0, 0.0), 6: (0.5, 1.0, 0.0),
    7: (0.0, 1.0, 0.0), 8: (0.0, 0.5, 0.0),
}


def _geometry(tmp_path, offset=0.0, name='geometry.npz'):
    path = tmp_path / name
    labels = np.asarray(sorted(COORDS), dtype=np.int64)
    xyz = np.asarray([COORDS[int(label)] for label in labels], dtype=np.float64)
    xyz[1, 2] += offset
    np.savez_compressed(
        path, node_labels=labels, node_xyz_m=xyz,
        element_labels_S8R5=np.asarray([1], dtype=np.int64),
        connectivity_S8R5=np.asarray([[1, 3, 5, 7, 2, 4, 6, 8]], dtype=np.int64),
        face_sign_S8R5=np.asarray([1], dtype=np.int8),
        element_labels_STRI65=np.asarray([], dtype=np.int64),
        connectivity_STRI65=np.zeros((0, 6), dtype=np.int64),
        face_sign_STRI65=np.asarray([], dtype=np.int8),
    )
    return path


def _derive(tmp_path):
    out = tmp_path / 'derived.inp'
    ledger = tmp_path / 'derivation.json'
    contract = tmp_path / 'contract.json'
    der.derive(FIXTURE, 'FIX', out, ledger, contract)
    return out, ledger, contract


def _prepare(tmp_path, **overrides):
    parent, derivation, contract = _derive(tmp_path)
    geometry = _geometry(tmp_path)
    kwargs = dict(geometry_stage='reference')
    kwargs.update(overrides)
    return prep.prepare(parent, geometry, tmp_path / 'trial.inp', RAY, 2.0, 'FIX',
                        tmp_path / 'prepare.json', contract, derivation, **kwargs)


def test_prepare_preserves_prefix_and_appends_srp_step(tmp_path):
    ledger = _prepare(tmp_path)
    assert ledger['guards']['parent_prefix_identical'] is True
    assert ledger['guards']['direct_edge_u3_absent'] is True
    assert ledger['guards']['boundary_op_new_absent'] is True
    deck_text = (tmp_path / 'trial.inp').read_text(encoding='utf-8')
    parent_text = (tmp_path / 'derived.inp').read_text(encoding='utf-8')
    assert deck_text.startswith(parent_text)
    assert '*Step, name=Step-SRP' in deck_text
    assert '*Cload, op=NEW' in deck_text
    assert deck_text.count('*Step, name=Step-GlobalTension') == 1
    assert deck_text.count('*Step, name=Step-SRP') == 1
    parsed = prep.parse_cload_block(deck_text)
    assert parsed
    total = np.zeros(3)
    for (label, dof), value in parsed.items():
        total[dof - 1] += value
    assert np.allclose(total, ledger['loads']['resultant_force_N'], rtol=1e-9, atol=1e-15)


def test_legacy_parent_is_rejected(tmp_path):
    contract_path = tmp_path / 'contract.json'
    contract = sc.build_support_contract(FIXTURE, 'FIX')
    contract_path.write_text(json.dumps(contract), encoding='utf-8')
    # Build a derivation-shaped ledger by hand only to reach parent validation.
    fake_derivation = tmp_path / 'fake-derivation.json'
    fake_derivation.write_text(json.dumps({
        'support_model': sc.SUPPORT_MODEL,
        'source': {'sha256': contract['source']['sha256']},
        'output': {'sha256': sc.sha256_file(FIXTURE)},
    }), encoding='utf-8')
    with pytest.raises(sc.ContractError, match='provenance'):
        prep.prepare(FIXTURE, _geometry(tmp_path), tmp_path / 'out.inp', RAY, 2.0, 'FIX',
                     tmp_path / 'prep.json', contract_path, fake_derivation)


def test_legacy_reference_deck_is_rejected(tmp_path):
    parent, derivation, contract = _derive(tmp_path)
    with pytest.raises(sc.ContractError, match='reference deck'):
        prep.prepare(parent, _geometry(tmp_path), tmp_path / 'out.inp', RAY, 2.0, 'FIX',
                     tmp_path / 'prep.json', contract, derivation,
                     reference_deck=FIXTURE)


def test_hold_state_without_receipt_is_rejected(tmp_path):
    parent, derivation, contract = _derive(tmp_path)
    state = tmp_path / 'hold.npz'
    np.savez_compressed(state, labels=np.asarray([1], dtype=np.int64))
    with pytest.raises(sc.ContractError, match='without a receipt'):
        prep.prepare(parent, _geometry(tmp_path), tmp_path / 'out.inp', RAY, 2.0, 'FIX',
                     tmp_path / 'prep.json', contract, derivation,
                     hold_state=state)


def test_deformed_stage_is_diagnostic_but_reference_stage_gates(tmp_path):
    parent, derivation, contract = _derive(tmp_path)
    geometry = _geometry(tmp_path, offset=0.01)
    ledger = prep.prepare(parent, geometry, tmp_path / 'out.inp', RAY, 2.0, 'FIX',
                          tmp_path / 'prep.json', contract, derivation,
                          geometry_stage='deformed')
    assert ledger['frame_provenance']['stage'] == 'deformed'
    assert ledger['frame_provenance']['reference_coordinate_gate_m'] is None
    assert ledger['frame_provenance']['reference_coordinate_delta_m'] == pytest.approx(0.01)

    with pytest.raises(sc.ContractError, match='reference geometry differs'):
        prep.prepare(parent, geometry, tmp_path / 'out2.inp', RAY, 2.0, 'FIX',
                     tmp_path / 'prep2.json', contract, derivation,
                     geometry_stage='reference')


def test_parent_digest_mismatch_is_rejected(tmp_path):
    parent, derivation, contract = _derive(tmp_path)
    parent.write_text(parent.read_text(encoding='utf-8') + '\n** tamper\n', encoding='utf-8')
    with pytest.raises(sc.ContractError, match='digest'):
        prep.prepare(parent, _geometry(tmp_path), tmp_path / 'out.inp', RAY, 2.0, 'FIX',
                     tmp_path / 'prep.json', contract, derivation)
