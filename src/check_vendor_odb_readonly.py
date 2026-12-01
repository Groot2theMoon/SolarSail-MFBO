"""Read-only vendor ODB extraction gate.

Default mode validates the ODB/contract inputs and writes a plan.  It does not
import Abaqus.  ``--execute`` is a separate, explicitly approved action: it
opens the ODB with ``readOnly=True``, calls the existing extractor, writes NPZ
and metadata to a separate output directory, and verifies the source ODB digest
before and after.  Missing fields are recorded as unavailable, never filled
with synthetic data.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

SCHEMA = 'vendor-readonly-extraction-check/v1'


class CheckError(RuntimeError):
    pass


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _load(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _write(path: Path, payload) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + '\n', encoding='utf-8', newline='\n')


def _validate(contract: dict) -> None:
    if contract.get('support_model') != 'fixed_anchor_cable_supported_v1':
        raise CheckError('contract is not a fixed-anchor support contract')
    for key in ('membrane', 'removal', 'outer_anchors', 'constraints'):
        if key not in contract:
            raise CheckError('contract lacks %r' % key)


def plan(odb: Path, contract_path: Path, step: str, outdir: Path) -> dict:
    odb = Path(odb)
    contract_path = Path(contract_path)
    if not odb.exists():
        raise CheckError('ODB does not exist: %s' % odb)
    if not contract_path.exists():
        raise CheckError('contract does not exist: %s' % contract_path)
    contract = _load(contract_path)
    _validate(contract)
    if not step:
        raise CheckError('step name is empty')
    return {
        'schema': SCHEMA,
        'status': 'dry-run',
        'approved': False,
        'execute': False,
        'odb': {'path': str(odb), 'sha256': _sha256(odb),
                'bytes': odb.stat().st_size},
        'contract': {'path': str(contract_path), 'sha256': _sha256(contract_path),
                     'support_model': contract['support_model']},
        'step': step,
        'outdir': str(outdir),
        'open_mode': 'readOnly=True',
        'source_output_isolated': True,
        'checks': [
            'abaqusConstants.NODAL SymbolicConstant',
            'actual nodeLabel and elementLabel values',
            'instance transform handling',
            'section point and precision metadata',
            'assembly RP node sets',
            'membrane U/RF/COORD availability',
            'cable S/E availability',
            'energy history availability',
        ],
        'execute_command': (
            'abaqus python check_vendor_odb_readonly.py --execute '
            '--odb ODB --contract CONTRACT --step STEP --outdir OUTDIR '
            '--approval-token TOKEN'
        ),
    }


def _required_availability(meta: dict, contract: dict) -> dict:
    membrane = contract['membrane']['instance']
    issues = []
    fields = meta.get('fields', {})
    membrane_fields = fields.get(membrane, {}).get('fields', {})
    for field in ('U', 'RF', 'COORD'):
        if not membrane_fields.get(field, {}).get('available'):
            issues.append('%s/%s unavailable' % (membrane, field))
    for target, detail in contract.get('outer_anchors', {}).items():
        for instance, label in detail.get('nodes', []):
            entry = fields.get(instance, {}).get('fields', {})
            for field in ('U', 'RF'):
                if not entry.get(field, {}).get('available'):
                    issues.append('%s.%d/%s unavailable' % (instance, label, field))
    return {'status': 'available' if not issues else 'unavailable', 'issues': issues}


def execute(odb: Path, contract_path: Path, step: str, outdir: Path,
            approval_token: Path) -> dict:
    odb = Path(odb)
    contract_path = Path(contract_path)
    outdir = Path(outdir)
    if not approval_token.exists():
        raise CheckError('approval token is missing')
    token = approval_token.read_text(encoding='utf-8').strip()
    before = _sha256(odb)
    if token != before:
        raise CheckError('approval token does not match the source ODB digest')
    plan_payload = plan(odb, contract_path, step, outdir)
    contract = _load(contract_path)
    try:
        from odbAccess import openOdb
    except ImportError as exc:
        raise CheckError('odbAccess is not available; run under Abaqus Python') from exc
    import numpy as np
    import export_fixed_anchor_state as exporter

    outdir.mkdir(parents=True, exist_ok=True)
    npz_path = outdir / ('%s.npz' % step.replace(' ', '_'))
    meta_path = outdir / ('%s.json' % step.replace(' ', '_'))
    odb_obj = openOdb(str(odb), readOnly=True)
    try:
        if step not in odb_obj.steps:
            raise CheckError('step %r is absent from the ODB' % step)
        payload, meta = exporter.extract_step(odb_obj.steps[step], odb_obj, contract, {})
        np.savez_compressed(npz_path, **payload)
        _write(meta_path, meta)
    finally:
        odb_obj.close()
    after = _sha256(odb)
    availability = _required_availability(meta, contract)
    result = dict(plan_payload)
    result.update({
        'status': ('completed' if before == after and availability['status'] == 'available'
                   else 'unavailable'),
        'approved': True,
        'execute': True,
        'odb_sha256_before': before,
        'odb_sha256_after': after,
        'source_unchanged': before == after,
        'outputs': {'npz': str(npz_path), 'npz_sha256': _sha256(npz_path),
                    'metadata': str(meta_path), 'metadata_sha256': _sha256(meta_path)},
        'field_availability': availability,
        'meta': meta,
    })
    _write(outdir / 'readiness.json', result)
    return result


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--odb', required=True, type=Path)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--step', required=True)
    parser.add_argument('--outdir', required=True, type=Path)
    parser.add_argument('--execute', action='store_true')
    parser.add_argument('--approval-token', type=Path)
    args = parser.parse_args(argv)
    try:
        if args.execute:
            if args.approval_token is None:
                parser.error('--execute requires --approval-token')
            result = execute(args.odb, args.contract, args.step, args.outdir,
                             args.approval_token)
        else:
            result = plan(args.odb, args.contract, args.step, args.outdir)
            Path(args.outdir).mkdir(parents=True, exist_ok=True)
            _write(Path(args.outdir) / 'readiness.json', result)
    except CheckError as exc:
        print(json.dumps({'status': 'rejected', 'error': str(exc)}, indent=2))
        return 2
    print(json.dumps(result, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
