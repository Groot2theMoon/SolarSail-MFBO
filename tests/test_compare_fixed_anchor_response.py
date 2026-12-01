import json

import numpy as np
import pytest

import compare_fixed_anchor_response as cmp
import derive_fixed_anchor_preload as der
import support_contract as sc
from conftest import FIXTURES


def test_flat_direction_and_force_are_analytic():
    direction = cmp.flat_direction((0.0, 0.0, -1.0))
    assert np.linalg.norm(direction) == 1.0
    assert direction[2] < 0.0
    force = cmp.flat_sail_force((0.0, 0.0, -1.0), 100.0)
    assert np.linalg.norm(force) > 0.0
    assert np.allclose(force / np.linalg.norm(force), direction)


def test_compare_reports_absolute_moment_and_flat_normalized_thrust():
    a = {
        'loaded_minus_hold_u3_m': {'max_abs': 0.010},
        'optical': {'useful_N': 1.0, 'moment_Nm': [0.0, 0.0, 1.0],
                    'flat_sail_force_magnitude_N': 100.0},
    }
    b = {
        'loaded_minus_hold_u3_m': {'max_abs': 0.012},
        'optical': {'useful_N': 1.1, 'moment_Nm': [0.0, 0.0, 1.5],
                    'flat_sail_force_magnitude_N': 100.0},
    }
    result = cmp.compare(a, b, 'within-family C1 vs C0')
    optical = result['optical_report_only']
    assert optical['delta_useful_N'] == pytest.approx(0.1)
    assert optical['relative_useful_delta'] == pytest.approx(0.001)
    assert optical['delta_moment_magnitude_Nm'] == 0.5
    assert result['delta_loaded_minus_hold_max_abs_m'] == 0.002
    assert 'not clamp-only' in result['note']
    assert 'interpretation' in result


def test_compare_without_optical_does_not_invent_a_ratio():
    result = cmp.compare({'loaded_minus_hold_u3_m': {'max_abs': 0.01}},
                         {'loaded_minus_hold_u3_m': {'max_abs': 0.02}}, 'report')
    assert result['optical_report_only']['a'] is None
    assert 'relative_useful_delta' not in result['optical_report_only']


def test_cable_area_is_resolved_per_instance(tmp_path):
    fixture = FIXTURES / 'fixed_anchor_fixture.inp'
    parent = tmp_path / 'derived.inp'
    derivation = tmp_path / 'derivation.json'
    contract_path = tmp_path / 'contract.json'
    der.derive(fixture, 'FIX', parent, derivation, contract_path)
    contract = json.loads(contract_path.read_text(encoding='utf-8'))
    deck = sc.parse_deck(parent)
    area, source = cmp._cable_area_for_instance(contract, deck, 'Inst_Cable_Top')
    assert area == pytest.approx(7.85398e-07)
    assert 'Wire' in source
    area, reason = cmp._cable_area_for_instance(contract, deck, 'MEMBRANE-1')
    assert area is None
    assert 'no solid section' in reason


def test_energy_is_step_and_region_specific():
    metadata = {'steps': {
        'Step-GlobalTension': {'energy': {'terminal': {
            'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
            'Assembly ASSEMBLY__ALLSD': {'value': 1e-8}}}},
        'Step-SRP': {'energy': {'terminal': {
            'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
            'Assembly ASSEMBLY__ALLSD': {'value': 0.5}}}},
    }}
    srp = cmp._energy(metadata, 'Step-SRP', 'Assembly ASSEMBLY')
    assert srp['status'] == 'ok' and srp['ALLSD'] == 0.5
    assert cmp._energy(metadata, 'NoStep', 'Assembly ASSEMBLY')['status'] == 'missing_step'
    assert cmp._energy(metadata, 'Step-SRP', 'Other')['status'] == 'missing_region'


class _PartDeck(object):
    def __init__(self):
        self.instances = {'A': {'part': 'PA'}, 'B': {'part': 'PB'}}
        self.parts = {
            'PA': {'elsets': {'Wire': {1}}, 'sections': [
                {'type': 'solid section', 'params': {'elset': 'Wire'}, 'rows': ['1e-6,']}]},
            'PB': {'elsets': {'Wire': {1}}, 'sections': [
                {'type': 'solid section', 'params': {'elset': 'Wire'}, 'rows': ['2e-6,']}]},
        }


def test_compare_cable_area_is_part_scoped():
    deck = _PartDeck()
    assert cmp._cable_area_for_instance({}, deck, 'A')[0] == pytest.approx(1e-6)
    assert cmp._cable_area_for_instance({}, deck, 'B')[0] == pytest.approx(2e-6)
