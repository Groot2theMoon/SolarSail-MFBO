import json

import pytest

import check_vendor_odb_readonly as check
import support_contract as sc
from conftest import FIXTURES

FIXED_FIXTURE = FIXTURES / 'fixed_anchor_fixture.inp'


def _contract(tmp_path):
    contract = sc.build_support_contract(FIXED_FIXTURE, 'FIX')
    path = tmp_path / 'contract.json'
    sc.write_json(path, contract)
    return path


def test_dry_run_hashes_without_touching_the_odb(tmp_path):
    odb = tmp_path / 'existing.odb'
    odb.write_bytes(b'not-a-real-odb')
    contract = _contract(tmp_path)
    before = check._sha256(odb)
    result = check.plan(odb, contract, 'Step-GlobalTension', tmp_path / 'out')
    assert result['status'] == 'dry-run'
    assert result['execute'] is False
    assert result['approved'] is False
    assert result['open_mode'] == 'readOnly=True'
    assert result['odb']['sha256'] == before
    assert check._sha256(odb) == before
    assert not (tmp_path / 'out' / 'Step-GlobalTension.npz').exists()


def test_dry_run_rejects_a_non_fixed_anchor_contract(tmp_path):
    odb = tmp_path / 'existing.odb'
    odb.write_bytes(b'not-a-real-odb')
    contract = tmp_path / 'wrong.json'
    contract.write_text(json.dumps({'support_model': 'actuated_fivepoint_sail_v1'}),
                        encoding='utf-8')
    with pytest.raises(check.CheckError, match='fixed-anchor'):
        check.plan(odb, contract, 'Step-GlobalTension', tmp_path / 'out')


def test_execute_requires_the_source_digest_token(tmp_path):
    odb = tmp_path / 'existing.odb'
    odb.write_bytes(b'not-a-real-odb')
    contract = _contract(tmp_path)
    token = tmp_path / 'token.txt'
    token.write_text('wrong', encoding='utf-8')
    with pytest.raises(check.CheckError, match='does not match'):
        check.execute(odb, contract, 'Step-GlobalTension', tmp_path / 'out', token)
    assert not (tmp_path / 'out' / 'readiness.json').exists()
