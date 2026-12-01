import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import derive_fixed_anchor_preload as der
import run_fixed_anchor_problem as drv
import support_contract as sc
from conftest import FIXTURES

FIXTURE = FIXTURES / 'fixed_anchor_fixture.inp'
RAY = [0.0, 0.0, -1.0]
COORDS = {
    1: (0.0, 0.0, 0.0), 2: (0.5, 0.0, 0.0), 3: (1.0, 0.0, 0.0),
    4: (1.0, 0.5, 0.0), 5: (1.0, 1.0, 0.0), 6: (0.5, 1.0, 0.0),
    7: (0.0, 1.0, 0.0), 8: (0.0, 0.5, 0.0),
}


def _manifest():
    return {
        'approved': True,
        'force_residual': {'unit': 'N', 'scale': 'preload reaction scale',
                           'abs_tolerance': 1.0},
        'moment_residual': {'unit': 'N*m', 'scale': 'preload reaction scale',
                            'abs_tolerance': 1.0},
        'anchor_displacement': {'unit': 'm', 'abs_tolerance': 1e-12},
        'cable_axial': {'compression_tolerance_N': 0.0,
                        'tension_margin_N': 0.1,
                        'slack_strain_threshold': -1e-6},
        'energy_ratio': {'numerator': 'ALLSD', 'denominator': 'ALLIE',
                         'region': 'Assembly ASSEMBLY',
                         'min_denominator': 1e-12, 'max_ratio': 1e-3,
                         'interval': 'step'},
        'edge_displacement': {'mode': 'report_only'},
        'vf': {'mode': 'record_only'},
    }


def _geometry(tmp_path, name='geometry.npz'):
    path = tmp_path / name
    labels = np.asarray(sorted(COORDS), dtype=np.int64)
    xyz = np.asarray([COORDS[int(label)] for label in labels], dtype=np.float64)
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


def _labels_digest(labels):
    return hashlib.sha256(np.asarray(labels, dtype=np.int64).tobytes()).hexdigest()


def _hold(tmp_path, derivation):
    path = tmp_path / 'hold.npz'
    labels = np.asarray([1, 2, 3, 4, 5, 6, 7, 8], dtype=np.int64)
    np.savez_compressed(
        path, **{'labels__MEMBRANE-1': labels,
                 'terminal__Step-GlobalTension__MEMBRANE-1__U': np.zeros((8, 3))})
    receipt = tmp_path / 'hold-receipt.json'
    receipt.write_text(json.dumps({
        'schema': drv.STATE_RECEIPT_SCHEMA, 'support_model': sc.SUPPORT_MODEL,
        'model_id': 'FIX-v1', 'case': 'FIX', 'trial': 0,
        'parent_sha256': derivation['output']['sha256'],
        'input_sha256': hashlib.sha256(FIXTURE.read_bytes()).hexdigest(),
        'state_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'labels_sha256': _labels_digest(labels),
        'step': 'Step-GlobalTension', 'ray': RAY, 'success': True,
        'native_completed': True, 'state_export_valid': True,
        'mechanical_screen_passed': True, 'eligible_for_followup': True,
    }), encoding='utf-8')
    return path, receipt


class FakeRunner(object):
    def __init__(self, outdir, state_u=None):
        self.outdir = Path(outdir)
        self.state_u = state_u

    def native_dir(self, job):
        return self.outdir / 'native' / job

    def submit(self, deck, job, extractor):
        directory = self.native_dir(job)
        directory.mkdir(parents=True, exist_ok=True)
        (directory / (job + '.sta')).write_text(
            'SUMMARY OF JOB INFORMATION\n 1 1 1\nTHE ANALYSIS HAS COMPLETED SUCCESSFULLY\n',
            encoding='utf-8')
        (directory / (job + '.msg')).write_text('', encoding='utf-8')
        (directory / (job + '.dat')).write_text('dat\n', encoding='utf-8')
        (directory / (job + '.odb')).write_bytes(b'odb')
        return directory

    def extract(self, job, deck, step):
        directory = self.native_dir(job)
        labels = np.asarray([1, 2, 3, 4, 5, 6, 7, 8], dtype=np.int64)
        coords = np.asarray([COORDS[int(label)] for label in labels])
        u = np.zeros((8, 3)) if self.state_u is None else np.asarray(self.state_u)
        state = directory / (job + '-state.npz')
        prefix = 'terminal__%s__' % step
        np.savez_compressed(state, **{
            'labels__MEMBRANE-1': labels,
            prefix + 'MEMBRANE-1__U': u,
            prefix + 'MEMBRANE-1__RF': np.zeros((8, 3)),
            prefix + 'MEMBRANE-1__COORD': coords,
            'labels__Inst_Cable_Top': np.asarray([1, 2], dtype=np.int64),
            prefix + 'Inst_Cable_Top__U': np.zeros((2, 3)),
            prefix + 'Inst_Cable_Top__RF': np.zeros((2, 3)),
            prefix + 'Inst_Cable_Top__COORD': np.asarray([[1.2, 0.5, 0.0],
                                                         [1.7, 0.5, 0.0]]),
            prefix + 'Inst_Cable_Top__S__values': np.asarray([[1e6]]),
            prefix + 'Inst_Cable_Top__S__element_labels': np.asarray([1]),
            prefix + 'Inst_Cable_Top__S__integration_points': np.asarray([1]),
            prefix + 'Inst_Cable_Top__E__values': np.asarray([[1e-3]]),
            prefix + 'Inst_Cable_Top__E__element_labels': np.asarray([1]),
            prefix + 'Inst_Cable_Top__E__integration_points': np.asarray([1]),
        })
        meta = directory / (job + '-state.json')
        meta.write_text(json.dumps({'steps': {step: {'energy': {
            'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                         'Assembly ASSEMBLY__ALLSD': {'value': 1e-6}},
            'series': {'Assembly ASSEMBLY__ALLIE': {'time': [0.0, 1.0],
                                                    'value': [0.0, 1.0]},
                       'Assembly ASSEMBLY__ALLSD': {'time': [0.0, 1.0],
                                                    'value': [0.0, 1e-6]}}}}}}),
            encoding='utf-8')
        return state, meta


def _setup(tmp_path):
    outdir = tmp_path / 'run'
    outdir.mkdir()
    parent = tmp_path / 'derived.inp'
    derivation = tmp_path / 'derivation.json'
    contract = tmp_path / 'contract.json'
    der.derive(FIXTURE, 'FIX', parent, derivation, contract)
    derivation_payload = json.loads(derivation.read_text(encoding='utf-8'))
    geometry = _geometry(tmp_path)
    hold, hold_receipt = _hold(tmp_path, derivation_payload)
    config = {
        'support_model': sc.SUPPORT_MODEL, 'model_id': 'FIX-v1', 'case': 'FIX',
        'problem': 'FIXP', 'parent': str(parent), 'parent_contract': str(contract),
        'derivation': str(derivation), 'base_geometry': str(geometry),
        'hold_state': str(hold), 'hold_receipt': str(hold_receipt),
        'ray': RAY, 'factor': 2.0, 'outdir': str(outdir), 'job_prefix': 'FIX',
        'remote_dir': 'fix-remote', 'global_submission_cap': 2, 'case_submission_cap': 2,
        'max_trials': 2,
        'convergence': {'r_load_max': 1e-6, 'shape_relative_max': 1e-3,
                        'shape_resolution_m': 1e-12},
        'mechanical_screen': _manifest(),
        'optical_stability': {'mode': 'report_only',
                              'required_for_coupling_convergence': False},
    }
    config_path = tmp_path / 'config.json'
    config_path.write_text(json.dumps(config), encoding='utf-8')
    return config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt


def test_shape_metrics_zero_denominator_and_resolution():
    labels = [1, 2]
    zero = np.zeros(2)
    one = np.asarray([0.0, 1e-3])
    m = drv.shape_metrics(zero, zero, zero)
    assert m['shape_relative'] == 0.0 and m['shape_pass'] is True
    m = drv.shape_metrics(one, zero, one)
    assert m['shape_relative'] is None and m['shape_pass'] is False
    assert m['status'] == 'zero_denominator'
    m = drv.shape_metrics(np.asarray([0.0, 2e-12]), np.asarray([0.0, 1e-12]),
                          np.asarray([0.0, 1e-12]), threshold=1e-3, resolution_m=1e-9)
    assert m['shape_relative'] == pytest.approx(1.0)
    assert m['resolution_warning'] is True
    assert m['shape_pass'] is False


def test_evaluate_trial_requires_receipt_and_keeps_optical_report_only():
    record = {'native_receipt': {'valid': True}, 'r_load': 1e-7,
              'shape': {'shape_pass': True},
              'optical_stability': {'status': 'report_only'}}
    result = drv.evaluate_trial(record, True, 1e-6, 1e-3)
    assert result['load_shape_pass'] is True
    assert result['coupling_converged'] is True

    record = {'native_receipt': {'valid': False}, 'r_load': 1e-7,
              'shape': {'shape_pass': True}}
    result = drv.evaluate_trial(record, True, 1e-6, 1e-3)
    assert result['load_shape_pass'] is False
    assert result['coupling_converged'] is False


def test_mechanical_preflight_rejects_missing_numbers():
    manifest = _manifest()
    drv.validate_mechanical_preflight(manifest)
    broken = json.loads(json.dumps(manifest))
    broken['force_residual']['abs_tolerance'] = None
    with pytest.raises(drv.PreflightError, match='force_residual'):
        drv.validate_mechanical_preflight(broken)
    broken = json.loads(json.dumps(manifest))
    broken['approved'] = False
    with pytest.raises(drv.PreflightError, match='not approved'):
        drv.validate_mechanical_preflight(broken)
    broken = json.loads(json.dumps(manifest))
    broken['edge_displacement'] = {'mode': 'gate'}
    with pytest.raises(drv.PreflightError, match='abs_max_m'):
        drv.validate_mechanical_preflight(broken)


def test_submission_ledger_caps_and_active_job(tmp_path):
    ledger = drv.SubmissionLedger(tmp_path / 'ledger.json', 1, 1)
    ledger.begin('j1', 'srp')
    with pytest.raises(drv.ActiveJobError):
        ledger.begin('j2', 'srp')
    ledger.finish('j1', 'timeout')
    assert ledger.summary()['global_used'] == 1
    with pytest.raises(drv.BudgetExhausted):
        ledger.begin('j2', 'srp')


def test_native_receipt_requires_files_and_no_errors(tmp_path):
    job = 'J'
    directory = tmp_path
    (directory / (job + '.sta')).write_text(
        ' 1 2 3\nTHE ANALYSIS HAS COMPLETED SUCCESSFULLY\n', encoding='utf-8')
    (directory / (job + '.msg')).write_text('', encoding='utf-8')
    (directory / (job + '.dat')).write_text('x', encoding='utf-8')
    (directory / (job + '.odb')).write_bytes(b'x')
    assert drv.verify_native_receipt(directory, job)['valid'] is True
    (directory / (job + '.msg')).write_text('***ERROR: nope\n', encoding='utf-8')
    assert drv.verify_native_receipt(directory, job)['valid'] is False
    (directory / (job + '.msg')).write_text('', encoding='utf-8')
    (directory / (job + '.lck')).write_text('', encoding='utf-8')
    assert drv.verify_native_receipt(directory, job)['valid'] is False


def test_load_state_rejects_missing_receipt_and_corrupt_state(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    config = json.loads(config_path.read_text())
    contract_payload = json.loads(contract.read_text())
    derivation_payload = json.loads(derivation.read_text())
    state = tmp_path / 'state.npz'
    np.savez_compressed(state, **{
        'labels__MEMBRANE-1': np.asarray([1, 2, 3, 4, 5, 6, 7, 8]),
        'terminal__Step-SRP__MEMBRANE-1__U': np.zeros((8, 3))})
    with pytest.raises(drv.StateReceiptError, match='no receipt'):
        drv.load_state(state, tmp_path / 'missing.json', config, contract_payload,
                       derivation_payload, 'Step-SRP')
    receipt = tmp_path / 'receipt.json'
    receipt.write_text(json.dumps({
        'schema': drv.STATE_RECEIPT_SCHEMA, 'support_model': sc.SUPPORT_MODEL,
        'model_id': 'FIX-v1', 'case': 'FIX', 'trial': 1,
        'parent_sha256': derivation_payload['output']['sha256'],
        'state_sha256': 'wrong', 'labels_sha256': _labels_digest(np.arange(1, 9)),
        'step': 'Step-SRP', 'ray': RAY, 'success': True}), encoding='utf-8')
    with pytest.raises(drv.StateReceiptError, match='digest'):
        drv.load_state(state, receipt, config, contract_payload, derivation_payload, 'Step-SRP')


def test_run_srp_full_fixture_converges_with_fake_runner(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    runner = FakeRunner(outdir)
    result = drv.run_srp(config_path, runner=runner)
    assert result['status'] == 'criterion-met'
    assert result['trials_used'] == 2
    records = result['records']
    assert records['1']['load_shape_pass'] is True
    assert records['2']['coupling_converged'] is True
    assert records['2']['mechanical_screen']['status'] == 'pass'
    assert records['2']['optical_stability']['mode'] == 'report_only'
    assert result['budget']['global_used'] == 2
    assert result['budget']['case_used'] == 2
    assert (outdir / 'status.json').exists()
    assert (outdir / 't2-receipt.json').exists()


def test_run_srp_dry_run_prepares_without_submission(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    result = drv.run_srp(config_path, dry_run=True)
    assert result['status'] == 'dry-run'
    assert result['budget']['global_used'] == 0
    assert (outdir / 't1.inp').exists()
    assert not (outdir / 'submission-ledger.json').exists() or \
        json.loads((outdir / 'submission-ledger.json').read_text())['global_used'] == 0


def test_run_srp_stops_on_undefined_energy_ratio(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    config = json.loads(config_path.read_text())
    config['mechanical_screen']['energy_ratio']['min_denominator'] = 2.0
    config_path.write_text(json.dumps(config), encoding='utf-8')
    result = drv.run_srp(config_path, runner=FakeRunner(outdir))
    assert result['status'] == 'mechanical-screen-fail'
    assert result['trials_used'] == 1
    assert result['records']['1']['mechanical_screen']['status'] == 'fail'
    assert 'selected denominator' in ' '.join(
        result['records']['1']['mechanical_screen']['failures'])
    assert result['budget']['global_used'] == 1


def test_run_srp_rejects_unapproved_manifest_before_native(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    config = json.loads(config_path.read_text())
    config['mechanical_screen']['force_residual']['abs_tolerance'] = None
    config_path.write_text(json.dumps(config), encoding='utf-8')
    result = drv.run_srp(config_path, runner=FakeRunner(outdir))
    assert result['status'] == 'preflight-rejected'
    assert result['budget']['global_used'] == 0


def _screen_inputs(tmp_path):
    config_path, outdir, parent, derivation, contract_path, geometry, hold, hold_receipt = _setup(tmp_path)
    config = json.loads(config_path.read_text(encoding='utf-8'))
    contract = json.loads(contract_path.read_text(encoding='utf-8'))
    deck = sc.parse_deck(parent)
    labels = np.asarray([1, 2, 3, 4, 5, 6, 7, 8], dtype=np.int64)
    coords = np.asarray([COORDS[int(label)] for label in labels])
    state = tmp_path / 'screen-state.npz'
    np.savez_compressed(state, **{
        'labels__MEMBRANE-1': labels,
        'terminal__Step-SRP__MEMBRANE-1__U': np.zeros((8, 3)),
        'terminal__Step-SRP__MEMBRANE-1__RF': np.zeros((8, 3)),
        'terminal__Step-SRP__MEMBRANE-1__COORD': coords,
        'labels__Inst_Cable_Top': np.asarray([1, 2], dtype=np.int64),
        'terminal__Step-SRP__Inst_Cable_Top__U': np.zeros((2, 3)),
        'terminal__Step-SRP__Inst_Cable_Top__RF': np.zeros((2, 3)),
        'terminal__Step-SRP__Inst_Cable_Top__COORD': np.asarray([[1.2, 0.5, 0.0],
                                                                 [1.7, 0.5, 0.0]]),
        'terminal__Step-SRP__Inst_Cable_Top__S__values': np.asarray([[1e6]]),
        'terminal__Step-SRP__Inst_Cable_Top__S__element_labels': np.asarray([1]),
        'terminal__Step-SRP__Inst_Cable_Top__S__integration_points': np.asarray([1]),
        'terminal__Step-SRP__Inst_Cable_Top__E__values': np.asarray([[1e-3]]),
        'terminal__Step-SRP__Inst_Cable_Top__E__element_labels': np.asarray([1]),
        'terminal__Step-SRP__Inst_Cable_Top__E__integration_points': np.asarray([1]),
    })
    meta = tmp_path / 'screen-meta.json'
    meta.write_text(json.dumps({'steps': {'Step-SRP': {'energy': {
        'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                     'Assembly ASSEMBLY__ALLSD': {'value': 1e-6}},
        'series': {'Assembly ASSEMBLY__ALLIE': {'time': [0.0, 1.0],
                                                'value': [0.0, 1.0]},
                   'Assembly ASSEMBLY__ALLSD': {'time': [0.0, 1.0],
                                                'value': [0.0, 1e-6]}}}}}}),
        encoding='utf-8')
    return config, contract, deck, state, meta


def _modified_state(state, out, mutate):
    z = np.load(state)
    payload = {key: z[key] for key in z.files}
    mutate(payload)
    np.savez_compressed(out, **payload)
    return out


def _screen(config, contract, deck, state, meta, applied_force=None):
    return drv.mechanical_screen(state, meta, contract, config, 'Step-SRP', deck,
                                 applied_force=applied_force, applied_moment=None)


def test_mechanical_screen_uses_common_reference_point_for_reaction_moment(tmp_path):
    config, contract, deck, state, meta = _screen_inputs(tmp_path)

    def reaction_force(payload):
        payload['terminal__Step-SRP__Inst_Cable_Top__RF'] = np.asarray(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])

    state = _modified_state(state, tmp_path / 'reaction-state.npz', reaction_force)
    for reference, applied_moment in (
            ([0.0, 0.0, 0.0], [0.0, 0.0, 0.5]),
            ([10.0, 10.0, 0.0], [0.0, 0.0, -9.5])):
        result = drv.mechanical_screen(
            state, meta, contract, config, 'Step-SRP', deck,
            applied_force=[-1.0, 0.0, 0.0],
            applied_moment=applied_moment,
            reference_point_global=reference)
        gate = result['gates']['anchor_moment_residual']
        assert gate['value'] == pytest.approx(0.0, abs=1e-12)
        assert gate['reference_point_global'] == reference


def test_energy_terminal_uses_exact_step_and_region():
    metadata = {'steps': {
        'Step-GlobalTension': {'energy': {
            'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                         'Assembly ASSEMBLY__ALLSD': {'value': 1e-8}},
            'series': {'Assembly ASSEMBLY__ALLIE': {'time': [0, 1], 'value': [0.0, 1.0]},
                       'Assembly ASSEMBLY__ALLSD': {'time': [0, 1], 'value': [0.0, 1e-8]}}}},
        'Step-SRP': {'energy': {
            'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                         'Assembly ASSEMBLY__ALLSD': {'value': 0.5}},
            'series': {'Assembly ASSEMBLY__ALLIE': {'time': [0, 1], 'value': [0.0, 1.0]},
                       'Assembly ASSEMBLY__ALLSD': {'time': [0, 1], 'value': [0.0, 0.5]}}}},
    }}
    srp = drv._energy_terminal(metadata, 'Step-SRP', 'Assembly ASSEMBLY')
    assert srp['status'] == 'ok' and srp['ALLSD'] == 0.5 and srp['step'] == 'Step-SRP'
    preload = drv._energy_terminal(metadata, 'Step-GlobalTension', 'Assembly ASSEMBLY')
    assert preload['ALLSD'] == 1e-8
    missing_step = drv._energy_terminal(metadata, 'NoSuchStep', 'Assembly ASSEMBLY')
    assert missing_step['status'] == 'missing_step'
    missing_region = drv._energy_terminal(metadata, 'Step-SRP', 'Other REGION')
    assert missing_region['status'] == 'missing_region'
    manifest = _manifest()
    gate = drv._energy_gate(metadata, 'Step-SRP', manifest['energy_ratio'])
    assert gate['selected_ratio'] == pytest.approx(0.5)
    metadata['steps']['Step-SRP']['energy']['terminal']['OTHER REGION__ALLIE'] = {'value': 1.0}
    metadata['steps']['Step-SRP']['energy']['terminal']['OTHER REGION__ALLSD'] = {'value': 9.0}
    assert drv._energy_gate(metadata, 'Step-SRP', manifest['energy_ratio'])['selected_ratio'] == pytest.approx(0.5)


def test_energy_gate_step_added_requires_history():
    metadata = {'steps': {'Step-SRP': {'energy': {
        'terminal': {'Assembly ASSEMBLY__ALLIE': {'value': 1.0},
                     'Assembly ASSEMBLY__ALLSD': {'value': 0.5}}}}}}
    manifest = _manifest()
    gate = drv._energy_gate(metadata, 'Step-SRP', manifest['energy_ratio'])
    assert gate['gate_status'] == 'undefined'
    cumulative = json.loads(json.dumps(manifest['energy_ratio']))
    cumulative['interval'] = 'cumulative'
    gate = drv._energy_gate(metadata, 'Step-SRP', cumulative)
    assert gate['gate_status'] == 'ok'
    assert gate['selected_ratio'] == pytest.approx(0.5)


def test_mechanical_screen_partial_anchor_or_cable_is_unavailable(tmp_path):
    config, contract, deck, state, meta = _screen_inputs(tmp_path)

    def drop_anchor(payload):
        payload['labels__Inst_Cable_Top'] = np.asarray([1], dtype=np.int64)
        payload['terminal__Step-SRP__Inst_Cable_Top__U'] = np.zeros((1, 3))
        payload['terminal__Step-SRP__Inst_Cable_Top__RF'] = np.zeros((1, 3))
        payload['terminal__Step-SRP__Inst_Cable_Top__COORD'] = np.asarray([[1.2, 0.5, 0.0]])

    path = _modified_state(state, tmp_path / 'drop-anchor.npz', drop_anchor)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'unavailable'
    assert screen['mechanical_screen_passed'] is False
    assert screen['coverage']['anchor']['complete'] is False

    def u_nan(payload):
        payload['terminal__Step-SRP__Inst_Cable_Top__U'][1, 0] = np.nan

    path = _modified_state(state, tmp_path / 'u-nan.npz', u_nan)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'unavailable'
    assert screen['coverage']['anchor']['complete'] is False

    def rf_nan(payload):
        payload['terminal__Step-SRP__Inst_Cable_Top__RF'][1, 0] = np.inf

    path = _modified_state(state, tmp_path / 'rf-nan.npz', rf_nan)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'unavailable'
    assert screen['coverage']['anchor']['complete'] is False

    extra = json.loads(json.dumps(contract))
    extra['outer_anchors']['CABLE_EXTRA_ENDSET'] = {'nodes': [['Inst_Cable_Top', 1]]}
    path = _modified_state(state, tmp_path / 'two-anchors.npz', drop_anchor)
    screen = _screen(config, extra, deck, path, meta)
    assert screen['status'] == 'unavailable'
    assert screen['coverage']['anchor']['required'] == 2
    assert screen['coverage']['anchor']['complete'] is False

    def drop_s(payload):
        for key in list(payload):
            if key.endswith('Inst_Cable_Top__S__values') or key.endswith('Inst_Cable_Top__S__element_labels') or key.endswith('Inst_Cable_Top__S__integration_points'):
                del payload[key]

    path = _modified_state(state, tmp_path / 'no-s.npz', drop_s)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'unavailable'
    assert screen['coverage']['cable_S']['complete'] is False


def test_cable_strain_is_diagnostic_but_tension_margin_gates(tmp_path):
    config, contract, deck, state, meta = _screen_inputs(tmp_path)

    def negative_strain(payload):
        payload['terminal__Step-SRP__Inst_Cable_Top__E__values'] = np.asarray([[-1e-3]])

    path = _modified_state(state, tmp_path / 'negative-strain.npz', negative_strain)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'pass'
    assert screen['gates']['cable_axial']['min_strain'] == pytest.approx(-1e-3)
    assert screen['coverage']['cable_E']['available'] is True

    def low_tension(payload):
        payload['terminal__Step-SRP__Inst_Cable_Top__S__values'] = np.asarray([[1e4]])

    path = _modified_state(state, tmp_path / 'low-tension.npz', low_tension)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'fail'
    assert 'tension margin' in ' '.join(screen['failures'])

    def compression(payload):
        payload['terminal__Step-SRP__Inst_Cable_Top__S__values'] = np.asarray([[-1e6]])

    path = _modified_state(state, tmp_path / 'compression.npz', compression)
    screen = _screen(config, contract, deck, path, meta)
    assert screen['status'] == 'fail'
    assert 'compression' in ' '.join(screen['failures'])


def test_load_state_rejects_ineligible_receipt(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    config = json.loads(config_path.read_text(encoding='utf-8'))
    contract_payload = json.loads(contract.read_text(encoding='utf-8'))
    derivation_payload = json.loads(derivation.read_text(encoding='utf-8'))
    receipt = json.loads(hold_receipt.read_text(encoding='utf-8'))
    receipt['eligible_for_followup'] = False
    hold_receipt.write_text(json.dumps(receipt), encoding='utf-8')
    with pytest.raises(drv.StateReceiptError, match='not eligible'):
        drv.load_state(hold, hold_receipt, config, contract_payload,
                       derivation_payload, 'Step-GlobalTension')


def test_run_preload_mechanical_failure_is_not_followup_eligible(tmp_path):
    config_path, outdir, parent, derivation, contract, geometry, hold, hold_receipt = _setup(tmp_path)
    config = json.loads(config_path.read_text(encoding='utf-8'))
    config['mechanical_screen']['energy_ratio']['min_denominator'] = 2.0
    config_path.write_text(json.dumps(config), encoding='utf-8')
    result = drv.run_preload(config_path, runner=FakeRunner(outdir))
    assert result['status'] == 'mechanical-screen-fail'
    receipt = json.loads((outdir / 'preload-receipt.json').read_text(encoding='utf-8'))
    assert receipt['native_completed'] is True
    assert receipt['state_export_valid'] is True
    assert receipt['mechanical_screen_passed'] is False
    assert receipt['eligible_for_followup'] is False
    assert receipt['success'] is True
    contract_payload = json.loads(contract.read_text(encoding='utf-8'))
    derivation_payload = json.loads(derivation.read_text(encoding='utf-8'))
    with pytest.raises(drv.StateReceiptError, match='not eligible'):
        drv.load_state(outdir / 'preload-state.npz', outdir / 'preload-receipt.json',
                       config, contract_payload, derivation_payload, 'Step-GlobalTension')


class _PartDeck(object):
    def __init__(self):
        self.instances = {'A': {'part': 'PA'}, 'B': {'part': 'PB'}, 'C': {'part': 'PC'}}
        self.parts = {
            'PA': {'elsets': {'Wire': {1}}, 'sections': [
                {'type': 'solid section', 'params': {'elset': 'Wire'}, 'rows': ['1e-6,']}]},
            'PB': {'elsets': {'Wire': {1}}, 'sections': [
                {'type': 'solid section', 'params': {'elset': 'Wire'}, 'rows': ['2e-6,']}]},
            'PC': {'elsets': {'Wire': {1}}, 'sections': [
                {'type': 'solid section', 'params': {'elset': 'Wire'}, 'rows': ['1e-6,']},
                {'type': 'solid section', 'params': {'elset': 'Wire'}, 'rows': ['3e-6,']}]},
        }


def test_cable_area_is_part_scoped_not_global():
    deck = _PartDeck()
    area_a, source_a = drv._cable_area_for_instance({}, deck, 'A')
    area_b, source_b = drv._cable_area_for_instance({}, deck, 'B')
    assert area_a == pytest.approx(1e-6)
    assert area_b == pytest.approx(2e-6)
    assert 'Wire' in source_a and 'Wire' in source_b
    area_c, reason_c = drv._cable_area_for_instance({}, deck, 'C')
    assert area_c is None
    assert 'multiple section areas' in reason_c
