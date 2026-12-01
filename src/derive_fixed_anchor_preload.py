"""Derive the fixed-anchor preload parent from a qualified edge-fixed parent.

The only edit is removal of the named direct membrane-edge U3 restraint
(``BC_Edges_Only_Z`` / ``All_Edges_NoClamp, 3, 3``).  Every other keyword and
data line is preserved byte for byte; a short comment provenance block is
prepended.  The output is re-parsed and compared with the source before the
derivation ledger is accepted.

Usage:
    python derive_fixed_anchor_preload.py --source SRC.inp --case C0 \
        --out DERIVED.inp --ledger derivation.json --contract-out contract.json \
        [--reference-geometry geometry.npz]
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import List, Tuple

import support_contract as sc

DERIVATION_SCHEMA = 'fixed-anchor-preload-derivation/v1'


def _block_signature(block: sc.Block) -> dict:
    return {
        'name': block.name,
        'params': sorted(block.params.items()),
        'flags': sorted(block.flags),
        'data': [text for _, text in block.data()],
    }


def _boundary_signature(records) -> List[dict]:
    payload = []
    for record in records:
        payload.append({
            'scope': record.scope,
            'name': record.name,
            'op': record.op,
            'amplitude': record.amplitude,
            'rows': [[row.target, row.dof1, row.dof2, row.value] for row in record.rows],
        })
    return payload


def _line_numbers(start: int, end: int) -> List[int]:
    return list(range(start, end + 1))


def derive(source: Path, case_id: str, out: Path, ledger_path: Path,
           contract_path: Path, reference_geometry: Path = None,
           extra: dict = None) -> dict:
    source = Path(source)
    out = Path(out)
    if out.exists():
        raise FileExistsError('refusing to overwrite %s' % out)
    contract = sc.build_support_contract(source, case_id,
                                         reference_geometry=reference_geometry,
                                         extra=extra)
    deck = sc.parse_deck(source)
    target = sc.find_removal_record(deck)
    if target.name != sc.REMOVAL_BC_NAME:
        raise sc.ContractError('unexpected removal record name %r' % target.name)

    source_bytes = source.read_bytes()
    source_text = source_bytes.decode('utf-8', errors='strict')
    source_lines = source_text.splitlines(keepends=True)
    newline = '\r\n' if source_lines and source_lines[0].endswith('\r\n') else '\n'

    name_comment_lines = []
    for line_no, text in target.block.comments:
        if re.search(r'Name:\s*%s\b' % re.escape(target.name), text):
            name_comment_lines.append(line_no)
    if not name_comment_lines:
        raise sc.ContractError('cannot find the *Name comment for %s' % target.name)

    remove = set(_line_numbers(target.keyword_line, target.data_end_line))
    remove.update(name_comment_lines)
    removed = [{'line': line_no, 'text': source_lines[line_no - 1].rstrip('\r\n')}
               for line_no in sorted(remove)]

    provenance = [
        '** DERIVED: %s' % sc.SUPPORT_MODEL,
        '** source: %s' % source.as_posix(),
        '** source_sha256: %s' % sc.sha256_file(source),
        '** source_case: %s' % case_id,
        '** removed_bc: %s (%s, %d, %d)' % (
            target.name, target.rows[0].target, target.rows[0].dof1, target.rows[0].dof2),
        '** removed_lines: %d-%d' % (target.keyword_line, target.data_end_line),
        '** removed_nodes: %d' % contract['removal']['node_count'],
        '** This deck removes only the direct membrane-edge U3 restraint;',
        '** cables, distributing couplings, ties, patch clouds and outer anchors are unchanged.',
        '',
    ]
    provenance_lines = [line + newline for line in provenance]

    retained = [line for index, line in enumerate(source_lines, start=1)
                if index not in remove]
    if retained and not retained[-1].endswith(('\n', '\r')):
        retained[-1] = retained[-1] + newline
    output_text = ''.join(provenance_lines + retained)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(output_text.encode('utf-8'))

    # ---- read back and verify ------------------------------------------
    derived = sc.parse_deck(out)
    derived_lines = out.read_text(encoding='utf-8').splitlines(keepends=True)
    added = [{'line': index, 'text': line.rstrip('\r\n')}
             for index, line in enumerate(derived_lines[:len(provenance_lines)], start=1)]

    source_blocks = [_block_signature(block) for block in deck.blocks
                     if block.keyword_line != target.keyword_line]
    derived_blocks = [_block_signature(block) for block in derived.blocks]
    if source_blocks != derived_blocks:
        first = next((i for i, (a, b) in enumerate(zip(source_blocks, derived_blocks))
                      if a != b), min(len(source_blocks), len(derived_blocks)))
        raise sc.ContractError('non-boundary keyword blocks changed at index %d: %r vs %r'
                               % (first, source_blocks[first] if first < len(source_blocks) else None,
                                  derived_blocks[first] if first < len(derived_blocks) else None))
    if len(derived.blocks) != len(deck.blocks) - 1:
        raise sc.ContractError('derived deck has %d blocks, expected %d'
                               % (len(derived.blocks), len(deck.blocks) - 1))

    source_boundaries = _boundary_signature([r for r in deck.boundaries
                                             if r.keyword_line != target.keyword_line])
    derived_boundaries = _boundary_signature(derived.boundaries)
    if source_boundaries != derived_boundaries:
        raise sc.ContractError('boundary records other than the target changed')

    if any(r.name == sc.REMOVAL_BC_NAME for r in derived.boundaries):
        raise sc.ContractError('derived deck still contains %s' % sc.REMOVAL_BC_NAME)
    removal_keys = {(instance, label, dof)
                    for instance, label, dof in sc._resolve_boundary_rows(deck, target)}
    derived_ledger = sc.effective_boundary_ledger(derived)
    leftover = [entry for entry in derived_ledger
                if (entry['instance'], entry['label'], entry['dof']) in removal_keys]
    if leftover:
        raise sc.ContractError('derived deck still constrains membrane-edge U3: %s'
                               % leftover[:5])

    derived_contract = sc.build_support_contract(
        out, case_id, reference_geometry=reference_geometry, extra=extra,
        require_removal=False,
        removal_spec={'bc_name': target.name,
                      'target_set': target.rows[0].target,
                      'line_range': [target.keyword_line, target.data_end_line],
                      'nodes': contract['removal']['nodes']})

    def content(payload):
        """Drop absolute line numbers, which necessarily shift in the derived deck."""
        volatile = {'keyword_line', 'line', 'line_range', 'data_end_line',
                    'source_line_range', 'removed_line_numbers'}
        if isinstance(payload, dict):
            return {key: content(value) for key, value in payload.items()
                    if key not in volatile}
        if isinstance(payload, list):
            return [content(value) for value in payload]
        return payload

    for key in ('initial_stress', 'materials', 'sections', 'mesh',
                'patch_clouds', 'outer_anchors', 'constraints',
                'instance_transforms', 'seed'):
        if content(derived_contract[key]) != content(contract[key]):
            raise sc.ContractError('%s changed between source and derived deck' % key)
    if derived_contract['guards']['no_spring_or_dashpot'] is not True:
        raise sc.ContractError('derived deck introduces a spring/dashpot')
    if derived_contract['guards']['no_boundary_op_new'] is not True:
        raise sc.ContractError('derived deck introduces *Boundary, OP=NEW')

    # Exact diff allowlist.
    expected_retained = [line for index, line in enumerate(source_lines, start=1)
                         if index not in remove]
    actual_retained = derived_lines[len(provenance_lines):]
    if expected_retained != actual_retained:
        raise sc.ContractError('derived deck differs beyond the provenance/removal allowlist')
    if source_text == out.read_text(encoding='utf-8'):
        raise sc.ContractError('derived deck is byte-identical to source')

    ledger = {
        'schema': DERIVATION_SCHEMA,
        'support_model': sc.SUPPORT_MODEL,
        'case': case_id,
        'source': {'path': str(source), 'sha256': sc.sha256_file(source),
                   'bytes': source.stat().st_size},
        'output': {'path': str(out), 'sha256': sc.sha256_file(out),
                   'bytes': out.stat().st_size},
        'removal': {
            'bc_name': target.name,
            'target_set': target.rows[0].target,
            'dof': [target.rows[0].dof1, target.rows[0].dof2],
            'source_line_range': [target.keyword_line, target.data_end_line],
            'removed_line_numbers': sorted(remove),
            'removed_node_count': contract['removal']['node_count'],
            'removed_patch_intersection': contract['removal_patch_intersection'],
        },
        'diff': {
            'removed_lines': removed,
            'added_lines': added,
            'retained_lines': len(actual_retained),
            'allowlist_only': True,
        },
        'verification': {
            'block_count_source': len(deck.blocks),
            'block_count_derived': len(derived.blocks),
            'non_boundary_blocks_identical': True,
            'preserved_boundary_records_identical': True,
            'no_direct_edge_u3_in_derived': True,
            'initial_stress_identical': True,
            'materials_sections_identical': True,
            'mesh_identical': True,
            'patch_clouds_identical': True,
            'outer_anchors_identical': True,
            'couplings_ties_identical': True,
            'no_spring_or_dashpot': True,
            'no_boundary_op_new': True,
            'derived_contract_sha256': derived_contract['contract_sha256'],
        },
    }
    sc.write_json(ledger_path, ledger)
    sc.write_json(contract_path, contract)
    return ledger


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--case', required=True)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--ledger', required=True, type=Path)
    parser.add_argument('--contract-out', required=True, type=Path)
    parser.add_argument('--reference-geometry', type=Path)
    args = parser.parse_args(argv)
    ledger = derive(args.source, args.case, args.out, args.ledger,
                    args.contract_out, reference_geometry=args.reference_geometry)
    print(json.dumps({'case': args.case, 'out': ledger['output'],
                      'removed': len(ledger['diff']['removed_lines']),
                      'verification': ledger['verification']}, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
