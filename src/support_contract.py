"""Freeze and verify the support/BC contract of a cable-supported sail deck.

The model of interest keeps the real corner/clamp cables, their distributing
couplings, ties, membrane patch clouds and outer cable-end restraints.  It
removes only the direct membrane-edge U3 restraint (``BC_Edges_Only_Z``).
This module parses a qualified Abaqus input deck without running Abaqus and
produces an instance-qualified contract suitable for derivation + tests.

Fail-closed rules:
* unknown ``*Include`` is rejected;
* duplicate sets/surfaces, unknown BC targets and malformed DOF ranges are
  rejected;
* ``*Boundary, OP=NEW`` and ``*Amplitude`` on a boundary record are recorded
  and rejected for this model family (they make inherited restraint ambiguous);
* a direct U3 restraint on a membrane boundary node is identified by name and
  resolved node set, never by deleting every ``3, 3`` row.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

SUPPORT_MODEL = 'fixed_anchor_cable_supported_v1'
ASSEMBLY = 'ASSEMBLY'
REMOVAL_BC_NAME = 'BC_Edges_Only_Z'
REMOVAL_TARGET_SET = 'All_Edges_NoClamp'
MEMBRANE_PART = 'MEMBRANE'
MEMBRANE_INSTANCE = 'MEMBRANE-1'

# Quadratic/linear shell edge topology: (corner a, corner b, midside or None).
EDGE_TOPOLOGY = {
    'S8R5': ((0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)),
    'S8': ((0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)),
    'S9R5': ((0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)),
    'S4R': ((0, 1, None), (1, 2, None), (2, 3, None), (3, 0, None)),
    'S4': ((0, 1, None), (1, 2, None), (2, 3, None), (3, 0, None)),
    'STRI65': ((0, 1, 3), (1, 2, 4), (2, 0, 5)),
    'STRI3': ((0, 1, None), (1, 2, None), (2, 0, None)),
    'S3': ((0, 1, None), (1, 2, None), (2, 0, None)),
}


class ContractError(ValueError):
    """A deck or request violates the frozen support contract."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def canonical_sha256(obj) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True)
    return hashlib.sha256(raw.encode('ascii')).hexdigest()


def _split_csv(text: str) -> List[str]:
    return [part.strip() for part in text.split(',')]


def _parse_keyword_line(line: str) -> Tuple[str, Dict[str, str], Set[str]]:
    parts = _split_csv(line[1:])
    name = parts[0].strip().lower()
    params: Dict[str, str] = {}
    flags: Set[str] = set()
    for part in parts[1:]:
        if not part:
            continue
        if '=' in part:
            key, value = part.split('=', 1)
            params[key.strip().lower()] = value.strip()
        else:
            flags.add(part.strip().lower())
    return name, params, flags


def _non_comment_data(block: 'Block') -> List[Tuple[int, str]]:
    """Return (1-based line number, text) for meaningful block data lines."""
    rows = []
    for offset, line in enumerate(block.raw_data):
        line_no = block.keyword_line + 1 + offset
        if not line.strip() or line.lstrip().startswith('**'):
            continue
        rows.append((line_no, line.rstrip('\r\n')))
    return rows


def _int_list(text: str) -> List[int]:
    return [int(token) for token in text.replace(',', ' ').split() if token]


def _expand_labels(rows: Sequence[Tuple[int, str]], generate: bool) -> List[int]:
    labels: List[int] = []
    for _, text in rows:
        values = _int_list(text)
        if not values:
            continue
        if generate:
            if len(values) != 3:
                raise ContractError('generate set row must have start,end,increment: %r' % text)
            start, end, increment = values
            if increment == 0:
                raise ContractError('generate set increment is zero')
            if (end - start) * increment < 0:
                raise ContractError('generate set range has inconsistent sign: %r' % text)
            labels.extend(range(start, end + (1 if increment > 0 else -1), increment))
        else:
            labels.extend(values)
    if len(labels) != len(set(labels)):
        raise ContractError('set definition contains duplicate labels')
    return labels


@dataclass
class Block:
    name: str
    params: Dict[str, str]
    flags: Set[str]
    keyword_line: int
    raw_data: List[str]
    comments: List[Tuple[int, str]] = field(default_factory=list)

    def data(self) -> List[Tuple[int, str]]:
        return _non_comment_data(self)

    def data_end_line(self) -> int:
        rows = self.data()
        if not rows:
            return self.keyword_line
        return rows[-1][0]


@dataclass
class BoundaryRow:
    target: str
    dof1: int
    dof2: int
    value: float
    line_no: int
    text: str


@dataclass
class BoundaryRecord:
    scope: str
    block: Block
    rows: List[BoundaryRow]
    name: str
    op: Optional[str]
    amplitude: Optional[str]

    @property
    def keyword_line(self) -> int:
        return self.block.keyword_line

    @property
    def data_end_line(self) -> int:
        return self.block.data_end_line()


@dataclass
class Deck:
    path: Path
    text: str
    lines: List[str]
    blocks: List[Block]
    parts: Dict[str, dict]
    instances: Dict[str, dict]
    assembly_nodes: Dict[int, Tuple[float, float, float]]
    assembly_nsets: Dict[str, dict]
    assembly_elsets: Dict[str, dict]
    surfaces: Dict[str, dict]
    boundaries: List[BoundaryRecord]
    initial_conditions: List[dict]
    couplings: List[dict]
    ties: List[dict]
    materials: Dict[str, dict]
    sections: List[dict]
    amplitudes: List[Block]
    spring_blocks: List[Block]
    restart_read: List[Block]
    transforms: List[Block]
    transform_scopes: Dict[int, str]
    unexpected_constraints: List[Block]
    steps: List[str]

    # ---- set / surface resolution -------------------------------------
    def _instance_part(self, instance: str) -> dict:
        if instance not in self.instances:
            raise ContractError('unknown instance %r' % instance)
        part_name = self.instances[instance]['part']
        if part_name not in self.parts:
            raise ContractError('instance %r references unknown part %r' % (instance, part_name))
        return self.parts[part_name]

    def resolve_nset(self, target: str) -> List[Tuple[str, int]]:
        target = target.strip()
        if '.' in target:
            instance, name = target.split('.', 1)
            part = self._instance_part(instance)
            if name not in part['nsets']:
                raise ContractError('unknown node set %r in instance %r' % (name, instance))
            return [(instance, label) for label in sorted(part['nsets'][name])]
        if target in self.assembly_nsets:
            record = self.assembly_nsets[target]
            if record['instance'] is not None:
                return [(record['instance'], label) for label in sorted(record['labels'])]
            return [(ASSEMBLY, label) for label in sorted(record['labels'])]
        if re.fullmatch(r'[0-9]+', target):
            return [(ASSEMBLY, int(target))]
        raise ContractError('unknown node set or node label %r' % target)

    def resolve_elset(self, target: str) -> List[Tuple[str, int]]:
        target = target.strip()
        if '.' in target:
            instance, name = target.split('.', 1)
            part = self._instance_part(instance)
            if name not in part['elsets']:
                raise ContractError('unknown element set %r in instance %r' % (name, instance))
            return [(instance, label) for label in sorted(part['elsets'][name])]
        if target in self.assembly_elsets:
            record = self.assembly_elsets[target]
            if record['instance'] is not None:
                return [(record['instance'], label) for label in sorted(record['labels'])]
            return [(ASSEMBLY, label) for label in sorted(record['labels'])]
        if re.fullmatch(r'[0-9]+', target):
            return [(ASSEMBLY, int(target))]
        raise ContractError('unknown element set or element label %r' % target)

    def surface_nodes(self, surface: str) -> List[Tuple[str, int]]:
        if surface not in self.surfaces:
            raise ContractError('unknown surface %r' % surface)
        record = self.surfaces[surface]
        if record['type'] != 'node':
            raise ContractError('surface %r is not a node surface' % surface)
        nodes: List[Tuple[str, int]] = []
        for name in record['sets']:
            nodes.extend(self.resolve_nset(name))
        if not nodes:
            raise ContractError('surface %r resolves to no nodes' % surface)
        if len(nodes) != len(set(nodes)):
            raise ContractError('surface %r resolves to duplicate nodes' % surface)
        return nodes

    def instance_point(self, instance: str, label: int) -> Tuple[float, float, float]:
        part = self._instance_part(instance)
        if label not in part['nodes']:
            raise ContractError('node %r not in part of instance %r' % (label, instance))
        return apply_instance_transform(self.instances[instance], part['nodes'][label])


def parse_keyword_blocks(lines: Sequence[str]) -> List[Block]:
    starts = [i for i, line in enumerate(lines) if line.startswith('*') and not line.startswith('**')]
    blocks: List[Block] = []
    for index, start in enumerate(starts):
        end = starts[index + 1] - 1 if index + 1 < len(starts) else len(lines) - 1
        name, params, flags = _parse_keyword_line(lines[start])
        comments: List[Tuple[int, str]] = []
        cursor = start - 1
        while cursor >= 0 and lines[cursor].startswith('**'):
            comments.insert(0, (cursor + 1, lines[cursor]))
            cursor -= 1
        blocks.append(Block(name=name, params=params, flags=flags, keyword_line=start + 1,
                            raw_data=list(lines[start + 1:end + 1]), comments=comments))
    return blocks


def _require(params: Dict[str, str], key: str, block: Block) -> str:
    if key not in params or not params[key]:
        raise ContractError('missing %r on *%s at line %d' % (key, block.name, block.keyword_line))
    return params[key]


def _parse_nodes(rows: Sequence[Tuple[int, str]]) -> Dict[int, Tuple[float, float, float]]:
    nodes: Dict[int, Tuple[float, float, float]] = {}
    for line_no, text in rows:
        values = [token for token in text.replace(',', ' ').split() if token]
        if len(values) < 4:
            raise ContractError('malformed *Node row at line %d: %r' % (line_no, text))
        label = int(values[0])
        if label in nodes:
            raise ContractError('duplicate *Node label %d at line %d' % (label, line_no))
        xyz = tuple(float(token) for token in values[1:4])
        if len(xyz) != 3 or not all(math.isfinite(value) for value in xyz):
            raise ContractError('non-finite node coordinate at line %d' % line_no)
        nodes[label] = xyz
    return nodes


def _parse_elements(rows: Sequence[Tuple[int, str]], element_type: str) -> List[Tuple[int, str, Tuple[int, ...]]]:
    elements = []
    for line_no, text in rows:
        values = _int_list(text)
        if len(values) < 2:
            raise ContractError('malformed *Element row at line %d: %r' % (line_no, text))
        elements.append((values[0], element_type, tuple(values[1:])))
    return elements


def _parse_boundary_record(block: Block, scope: str) -> BoundaryRecord:
    rows: List[BoundaryRow] = []
    for line_no, text in block.data():
        tokens = _split_csv(text)
        if len(tokens) < 2 or not tokens[0]:
            raise ContractError('malformed *Boundary row at line %d: %r' % (line_no, text))
        target = tokens[0]
        try:
            dof1 = int(tokens[1])
            dof2 = int(tokens[2]) if len(tokens) > 2 and tokens[2] else dof1
            value = float(tokens[3]) if len(tokens) > 3 and tokens[3] else 0.0
        except ValueError as exc:
            raise ContractError('malformed *Boundary row at line %d: %r' % (line_no, text)) from exc
        if not (1 <= dof1 <= dof2 <= 6):
            raise ContractError('invalid DOF range %d..%d at line %d' % (dof1, dof2, line_no))
        if not math.isfinite(value):
            raise ContractError('non-finite boundary value at line %d' % line_no)
        rows.append(BoundaryRow(target=target, dof1=dof1, dof2=dof2, value=value,
                                line_no=line_no, text=text))
    if not rows:
        raise ContractError('*Boundary at line %d has no data rows' % block.keyword_line)
    name = ''
    for _, comment in block.comments:
        match = re.search(r'Name:\s*([^,]+?)\s+Type:', comment)
        if match:
            name = match.group(1).strip()
    op = block.params.get('op')
    if op is not None:
        op = op.lower()
    return BoundaryRecord(scope=scope, block=block, rows=rows, name=name, op=op,
                          amplitude=block.params.get('amplitude'))


REFERENCE_COORD_ATOL_M = 1e-6


def reference_coordinate_mismatches(deck: Deck, instance: str, nodes: dict,
                                    atol_m: float = REFERENCE_COORD_ATOL_M) -> List[str]:
    """Compare instance-qualified reference coordinates with the source deck."""
    if instance not in deck.instances:
        return ['unknown instance %r' % instance]
    part = deck.parts[deck.instances[instance]['part']]
    expected = {int(label) for label in part['nodes']}
    actual = {int(label) for label in nodes}
    mismatches = []
    if actual != expected:
        mismatches.append('labels differ: missing=%s extra=%s'
                          % (sorted(expected - actual)[:5],
                             sorted(actual - expected)[:5]))
    for label in sorted(expected & actual):
        xyz = nodes[label]
        if len(xyz) != 3 or not all(math.isfinite(float(v)) for v in xyz):
            mismatches.append('%d has non-finite coordinates' % label)
            continue
        reference = deck.instance_point(instance, label)
        if any(abs(float(a) - float(b)) > atol_m for a, b in zip(xyz, reference)):
            mismatches.append('%d differs from source reference' % label)
    return mismatches


def parse_deck(path: Path) -> Deck:
    path = Path(path)
    text = path.read_text(encoding='utf-8')
    lines = text.splitlines()
    blocks = parse_keyword_blocks(lines)
    parts: Dict[str, dict] = {}
    instances: Dict[str, dict] = {}
    assembly_nodes: Dict[int, Tuple[float, float, float]] = {}
    assembly_nsets: Dict[str, dict] = {}
    assembly_elsets: Dict[str, dict] = {}
    surfaces: Dict[str, dict] = {}
    boundaries: List[BoundaryRecord] = []
    initial_conditions: List[dict] = []
    couplings: List[dict] = []
    ties: List[dict] = []
    materials: Dict[str, dict] = {}
    sections: List[dict] = []
    amplitudes: List[Block] = []
    spring_blocks: List[Block] = []
    restart_read: List[Block] = []
    transforms: List[Block] = []
    transform_scopes: Dict[int, str] = {}
    unexpected_constraints: List[Block] = []
    steps: List[str] = []

    current_part: Optional[str] = None
    current_material: Optional[str] = None
    current_step: Optional[str] = None
    in_assembly = False
    pending_coupling: Optional[dict] = None

    for block in blocks:
        name = block.name
        if name == 'include':
            raise ContractError('unsupported *Include at line %d; refusing to guess included content'
                                % block.keyword_line)
        if name == 'part':
            part_name = _require(block.params, 'name', block)
            if part_name in parts:
                raise ContractError('duplicate part %r' % part_name)
            parts[part_name] = {'nodes': {}, 'elements': [], 'nsets': {}, 'elsets': {},
                                'sections': []}
            current_part = part_name
            current_material = None
            continue
        if name == 'end part':
            current_part = None
            continue
        if name == 'assembly':
            in_assembly = True
            current_part = None
            continue
        if name == 'end assembly':
            in_assembly = False
            continue
        if name == 'instance':
            instance_name = _require(block.params, 'name', block)
            part_name = _require(block.params, 'part', block)
            if instance_name in instances:
                raise ContractError('duplicate instance %r' % instance_name)
            if part_name not in parts:
                raise ContractError('instance %r references unknown part %r' % (instance_name, part_name))
            data = [text for _, text in block.data()]
            instances[instance_name] = {'name': instance_name, 'part': part_name,
                                        'transform_data': data}
            continue
        if name == 'step':
            current_step = _require(block.params, 'name', block)
            steps.append(current_step)
            continue
        if name == 'end step':
            current_step = None
            continue
        if name == 'node':
            nodes = _parse_nodes(block.data())
            if current_part is not None:
                if parts[current_part]['nodes']:
                    raise ContractError('multiple *Node blocks in part %r' % current_part)
                parts[current_part]['nodes'] = nodes
            else:
                if not in_assembly:
                    raise ContractError('*Node outside part/assembly at line %d' % block.keyword_line)
                for label, xyz in nodes.items():
                    if label in assembly_nodes:
                        raise ContractError('duplicate assembly node label %d' % label)
                    assembly_nodes[label] = xyz
            continue
        if name == 'element':
            if current_part is None:
                raise ContractError('*Element outside part at line %d' % block.keyword_line)
            element_type = _require(block.params, 'type', block)
            parts[current_part]['elements'].extend(_parse_elements(block.data(), element_type))
            continue
        if name in ('nset', 'elset'):
            set_key = 'nset' if name == 'nset' else 'elset'
            set_name = block.params.get(set_key) or block.params.get('name')
            if not set_name:
                raise ContractError('missing %r on *%s at line %d'
                                    % (set_key, block.name, block.keyword_line))
            instance = block.params.get('instance')
            labels = set(_expand_labels(block.data(), 'generate' in block.flags))
            if instance is not None:
                if not in_assembly:
                    raise ContractError('set %r with INSTANCE= is outside *Assembly at line %d'
                                        % (set_name, block.keyword_line))
                if instance not in instances:
                    raise ContractError('set %r references unknown instance %r' % (set_name, instance))
                target = assembly_nsets if name == 'nset' else assembly_elsets
                if set_name in target:
                    raise ContractError('duplicate assembly set %r' % set_name)
                target[set_name] = {'instance': instance, 'labels': labels}
            elif current_part is not None:
                key = 'nsets' if name == 'nset' else 'elsets'
                if set_name in parts[current_part][key]:
                    raise ContractError('duplicate part set %r in %r' % (set_name, current_part))
                parts[current_part][key][set_name] = labels
            elif in_assembly:
                target = assembly_nsets if name == 'nset' else assembly_elsets
                if set_name in target:
                    raise ContractError('duplicate assembly set %r' % set_name)
                target[set_name] = {'instance': None, 'labels': labels}
            else:
                raise ContractError('set %r outside part/assembly at line %d' % (set_name, block.keyword_line))
            continue
        if name == 'surface':
            surface_name = _require(block.params, 'name', block)
            surface_type = block.params.get('type', 'ELEMENT').lower()
            if surface_name in surfaces:
                raise ContractError('duplicate surface %r' % surface_name)
            set_names = []
            for _, text in block.data():
                parts_row = _split_csv(text)
                if not parts_row or not parts_row[0]:
                    raise ContractError('malformed *Surface row at line %d' % block.keyword_line)
                set_names.append(parts_row[0])
            surfaces[surface_name] = {'type': surface_type, 'sets': set_names}
            continue
        if name == 'boundary':
            boundaries.append(_parse_boundary_record(block, current_step or 'initial'))
            continue
        if name == 'initial conditions':
            condition_type = block.params.get('type', '')
            initial_conditions.append({
                'type': condition_type,
                'keyword_line': block.keyword_line,
                'params': dict(block.params),
                'rows': [text for _, text in block.data()],
            })
            continue
        if name == 'coupling':
            coupling = {
                'name': _require(block.params, 'constraint name', block),
                'ref_node': _require(block.params, 'ref node', block),
                'surface': _require(block.params, 'surface', block),
                'keyword_line': block.keyword_line,
                'distributing': None,
            }
            couplings.append(coupling)
            pending_coupling = coupling
            continue
        if name == 'distributing':
            if pending_coupling is None:
                raise ContractError('*Distributing without preceding *Coupling at line %d'
                                    % block.keyword_line)
            pending_coupling['distributing'] = {
                'params': dict(block.params),
                'rows': [text for _, text in block.data()],
            }
            pending_coupling = None
            continue
        if name == 'tie':
            tie_name = block.params.get('name') or ('Tie_%d' % (len(ties) + 1))
            rows = [text for _, text in block.data()]
            if len(rows) != 1:
                raise ContractError('*Tie %r must have exactly one surface pair' % tie_name)
            pair = _split_csv(rows[0])
            if len(pair) < 2:
                raise ContractError('malformed *Tie row for %r' % tie_name)
            ties.append({'name': tie_name, 'surfaces': pair[:2],
                         'params': dict(block.params), 'keyword_line': block.keyword_line})
            continue
        if name == 'material':
            material_name = _require(block.params, 'name', block)
            if material_name in materials:
                raise ContractError('duplicate material %r' % material_name)
            materials[material_name] = {'name': material_name, 'density': None, 'elastic': None,
                                        'other': []}
            current_material = material_name
            continue
        if name == 'density':
            if current_material is None:
                raise ContractError('*Density without material at line %d' % block.keyword_line)
            rows = [text for _, text in block.data()]
            if len(rows) != 1:
                raise ContractError('*Density must have one row')
            materials[current_material]['density'] = rows[0]
            continue
        if name == 'elastic':
            if current_material is None:
                raise ContractError('*Elastic without material at line %d' % block.keyword_line)
            rows = [text for _, text in block.data()]
            if not rows:
                raise ContractError('*Elastic without data')
            materials[current_material]['elastic'] = {'params': dict(block.params), 'rows': rows}
            continue
        if name in ('shell section', 'solid section', 'beam section', 'membrane section'):
            section = {'type': name, 'params': dict(block.params),
                       'rows': [text for _, text in block.data()],
                       'keyword_line': block.keyword_line}
            sections.append(section)
            if current_part is not None:
                parts[current_part]['sections'].append(section)
            continue
        if name in ('amplitude',):
            amplitudes.append(block)
            continue
        if name.startswith('spring') or name.startswith('dashpot'):
            spring_blocks.append(block)
            continue
        if name == 'restart':
            read_flag = ('read' in block.flags or
                         str(block.params.get('read', 'no')).lower() not in ('no', '0', ''))
            if read_flag:
                restart_read.append(block)
            continue
        if name == 'transform':
            if in_assembly:
                scope = 'assembly'
            elif current_part is not None:
                scope = 'part'
            else:
                raise ContractError('*Transform outside part/assembly at line %d'
                                    % block.keyword_line)
            transforms.append(block)
            transform_scopes[block.keyword_line] = scope
            continue
        if name in ('equation', 'mpc', 'rigid body', 'connector', 'kinematic'):
            unexpected_constraints.append(block)
            continue
        # all other keywords (output, controls, static, section, etc.) are
        # retained in Deck.blocks and compared structurally by the deriver.

    if not parts:
        raise ContractError('deck defines no *Part')
    if not instances:
        raise ContractError('deck defines no *Instance')
    for instance_name, record in instances.items():
        part = parts[record['part']]
        for element_label, element_type, conn in part['elements']:
            for label in conn:
                if label not in part['nodes']:
                    raise ContractError('element %d in %r references missing node %d'
                                        % (element_label, instance_name, label))
    return Deck(path=path, text=text, lines=lines, blocks=blocks, parts=parts,
                instances=instances, assembly_nodes=assembly_nodes,
                assembly_nsets=assembly_nsets, assembly_elsets=assembly_elsets,
                surfaces=surfaces, boundaries=boundaries,
                initial_conditions=initial_conditions, couplings=couplings, ties=ties,
                materials=materials, sections=sections, amplitudes=amplitudes,
                spring_blocks=spring_blocks, restart_read=restart_read,
                transforms=transforms, transform_scopes=transform_scopes,
                unexpected_constraints=unexpected_constraints,
                steps=steps)


# ---- instance transforms -------------------------------------------------
def _rotation_matrix(axis: Sequence[float], angle_degrees: float) -> List[List[float]]:
    x, y, z = axis
    norm = math.sqrt(x * x + y * y + z * z)
    if norm <= 0.0:
        raise ContractError('zero rotation axis in *Instance transform')
    x, y, z = x / norm, y / norm, z / norm
    angle = math.radians(angle_degrees)
    c, s = math.cos(angle), math.sin(angle)
    one = 1.0 - c
    return [
        [c + x * x * one, x * y * one - z * s, x * z * one + y * s],
        [y * x * one + z * s, c + y * y * one, y * z * one - x * s],
        [z * x * one - y * s, z * y * one + x * s, c + z * z * one],
    ]


def instance_transform(record: dict) -> dict:
    """Return {'translation', 'rotation', 'point'} for an *Instance block."""
    rows = record.get('transform_data') or []
    translation = [0.0, 0.0, 0.0]
    rotation = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    point = [0.0, 0.0, 0.0]
    if len(rows) == 1:
        values = [float(token) for token in rows[0].replace(',', ' ').split() if token]
        if len(values) == 3:
            translation = values
        elif len(values) == 7:
            point, axis, angle = values[:3], values[3:6], values[6]
            rotation = _rotation_matrix(axis, angle)
        else:
            raise ContractError('unsupported one-line *Instance transform: %r' % rows[0])
    elif len(rows) == 2:
        first = [float(token) for token in rows[0].replace(',', ' ').split() if token]
        second = [float(token) for token in rows[1].replace(',', ' ').split() if token]
        if len(first) != 3 or len(second) != 7:
            raise ContractError('unsupported two-line *Instance transform: %r' % rows)
        translation, point = first, second[:3]
        rotation = _rotation_matrix(second[3:6], second[6])
    elif len(rows) > 2:
        raise ContractError('unsupported *Instance transform with %d data rows' % len(rows))
    return {'translation': translation, 'rotation': rotation, 'point': point}


def apply_instance_transform(record: dict, xyz: Sequence[float]) -> Tuple[float, float, float]:
    transform = instance_transform(record)
    rotation, point, translation = transform['rotation'], transform['point'], transform['translation']
    relative = [xyz[i] - point[i] for i in range(3)]
    rotated = [sum(rotation[i][j] * relative[j] for j in range(3)) for i in range(3)]
    return tuple(rotated[i] + point[i] + translation[i] for i in range(3))


def _orthonormal_check(rotation: Sequence[Sequence[float]], tolerance: float = 1e-9) -> bool:
    for i in range(3):
        for j in range(3):
            dot = sum(rotation[k][i] * rotation[k][j] for k in range(3))
            expected = 1.0 if i == j else 0.0
            if abs(dot - expected) > tolerance:
                return False
    det = (rotation[0][0] * (rotation[1][1] * rotation[2][2] - rotation[1][2] * rotation[2][1])
           - rotation[0][1] * (rotation[1][0] * rotation[2][2] - rotation[1][2] * rotation[2][0])
           + rotation[0][2] * (rotation[1][0] * rotation[2][1] - rotation[1][1] * rotation[2][0]))
    return abs(det - 1.0) <= tolerance


# ---- geometry topology ---------------------------------------------------
def membrane_boundary_nodes(part: dict) -> Set[int]:
    elements = part['elements']
    edge_counts: Dict[Tuple[int, int], int] = {}
    edge_mids: Dict[Tuple[int, int], Optional[int]] = {}
    for element_label, element_type, conn in elements:
        if element_type not in EDGE_TOPOLOGY:
            raise ContractError('unsupported membrane element type %r (element %d)'
                                % (element_type, element_label))
        for a_index, b_index, mid_index in EDGE_TOPOLOGY[element_type]:
            a, b = conn[a_index], conn[b_index]
            key = (a, b) if a <= b else (b, a)
            edge_counts[key] = edge_counts.get(key, 0) + 1
            edge_mids.setdefault(key, None if mid_index is None else conn[mid_index])
    boundary: Set[int] = set()
    for (a, b), count in edge_counts.items():
        if count != 1:
            continue
        boundary.add(a)
        boundary.add(b)
        mid = edge_mids[(a, b)]
        if mid is not None:
            boundary.add(mid)
    return boundary


def _mesh_summary(part: dict) -> dict:
    element_rows = sorted('%d,%s,%s' % (label, element_type, ','.join(str(v) for v in conn))
                          for label, element_type, conn in part['elements'])
    node_rows = sorted('%d,%.17g,%.17g,%.17g' % (label, xyz[0], xyz[1], xyz[2])
                       for label, xyz in part['nodes'].items())
    return {
        'nodes': len(part['nodes']),
        'elements': len(part['elements']),
        'element_types': {kind: sum(1 for row in part['elements'] if row[1] == kind)
                          for kind in sorted({row[1] for row in part['elements']})},
        'node_sha256': canonical_sha256(node_rows),
        'element_sha256': canonical_sha256(element_rows),
    }


# ---- set / BC analysis ---------------------------------------------------
def _qualified_sort(nodes: Iterable[Tuple[str, int]]) -> List[List]:
    return [[instance, int(label)] for instance, label in sorted(nodes)]


def _record_name(record: BoundaryRecord) -> str:
    return record.name


def _resolve_boundary_rows(deck: Deck, record: BoundaryRecord) -> List[Tuple[str, int, int]]:
    keys: List[Tuple[str, int, int]] = []
    for row in record.rows:
        nodes = deck.resolve_nset(row.target)
        if not nodes:
            raise ContractError('*Boundary target %r resolves to no nodes (line %d)'
                                % (row.target, row.line_no))
        for instance, label in nodes:
            for dof in range(row.dof1, row.dof2 + 1):
                keys.append((instance, label, dof))
    if len(keys) != len(set(keys)):
        raise ContractError('*Boundary at line %d constrains a node/dof twice'
                            % record.keyword_line)
    return keys


def effective_boundary_ledger(deck: Deck,
                              through_step: Optional[str] = None) -> List[dict]:
    """Instance-qualified effective BC ledger, propagating step inheritance."""
    if through_step is None:
        step_names = list(deck.steps)
    else:
        if through_step not in deck.steps:
            raise ContractError('unknown boundary-ledger step %r' % through_step)
        step_names = deck.steps[:deck.steps.index(through_step) + 1]
    state: Dict[Tuple[str, int, int], dict] = {}
    initial_records = [r for r in deck.boundaries if r.scope == 'initial']
    if any(r.op == 'new' for r in initial_records):
        state.clear()
    for record in initial_records:
        for instance, label, dof in _resolve_boundary_rows(deck, record):
            value = next(row.value for row in record.rows
                         if (instance, label) in deck.resolve_nset(row.target)
                         and row.dof1 <= dof <= row.dof2)
            state[(instance, label, dof)] = {
                'value': value, 'scope': 'initial',
                'source': record.name or ('*Boundary@%d' % record.keyword_line),
                'line': record.keyword_line,
            }
    for step_name in step_names:
        records = [r for r in deck.boundaries if r.scope == step_name]
        if any(r.op == 'new' for r in records):
            state.clear()
        for record in records:
            for instance, label, dof in _resolve_boundary_rows(deck, record):
                value = next(row.value for row in record.rows
                             if (instance, label) in deck.resolve_nset(row.target)
                             and row.dof1 <= dof <= row.dof2)
                state[(instance, label, dof)] = {
                    'value': value, 'scope': step_name,
                    'source': record.name or ('*Boundary@%d' % record.keyword_line),
                    'line': record.keyword_line,
                }
    return [
        {'instance': instance, 'label': label, 'dof': dof,
         'value': entry['value'], 'scope': entry['scope'],
         'source': entry['source'], 'line': entry['line']}
        for (instance, label, dof), entry in sorted(state.items())
    ]


def find_removal_record(deck: Deck, expected_name: str = REMOVAL_BC_NAME,
                        expected_target: str = REMOVAL_TARGET_SET,
                        expected_dof: int = 3,
                        membrane_instance: str = MEMBRANE_INSTANCE) -> BoundaryRecord:
    candidates = []
    for record in deck.boundaries:
        if record.scope != 'initial':
            continue
        if _record_name(record) != expected_name:
            continue
        if record.op not in (None, 'mod'):
            raise ContractError('%s has OP=%s; refusing ambiguous removal'
                                % (expected_name, record.op))
        if len(record.rows) != 1:
            raise ContractError('%s must have exactly one data row' % expected_name)
        row = record.rows[0]
        if row.target != expected_target:
            raise ContractError('%s target is %r, not %r'
                                % (expected_name, row.target, expected_target))
        if row.dof1 != expected_dof or row.dof2 != expected_dof:
            raise ContractError('%s DOF range is %d..%d, not %d'
                                % (expected_name, row.dof1, row.dof2, expected_dof))
        if abs(row.value) != 0.0:
            raise ContractError('%s has non-zero value %r' % (expected_name, row.value))
        nodes = deck.resolve_nset(row.target)
        if not nodes:
            raise ContractError('%s target resolves to no nodes' % expected_name)
        if {instance for instance, _ in nodes} != {membrane_instance}:
            raise ContractError('%s target is not confined to %r'
                                % (expected_name, membrane_instance))
        candidates.append(record)
    if len(candidates) != 1:
        raise ContractError('expected exactly one %s initial record, found %d'
                            % (expected_name, len(candidates)))
    record = candidates[0]
    removal_keys = {(instance, label, expected_dof)
                    for instance, label, _ in _resolve_boundary_rows(deck, record)}
    ledger = effective_boundary_ledger(deck)
    foreign = [entry for entry in ledger
               if (entry['instance'], entry['label'], entry['dof']) in removal_keys
               and entry['line'] != record.keyword_line]
    if foreign:
        raise ContractError('%s is redundantly constrained by %s; refusing partial removal'
                            % (expected_name, foreign[0]['source']))
    return record


# ---- main contract builder ----------------------------------------------
def build_support_contract(source: Path, case_id: str,
                           membrane_part: str = MEMBRANE_PART,
                           membrane_instance: str = MEMBRANE_INSTANCE,
                           reference_geometry: Optional[Path] = None,
                           extra: Optional[dict] = None,
                           require_removal: bool = True,
                           removal_spec: Optional[dict] = None) -> dict:
    deck = parse_deck(Path(source))
    if membrane_part not in deck.parts:
        raise ContractError('membrane part %r not found' % membrane_part)
    part = deck.parts[membrane_part]
    if membrane_instance not in deck.instances:
        raise ContractError('membrane instance %r not found' % membrane_instance)
    if deck.instances[membrane_instance]['part'] != membrane_part:
        raise ContractError('instance %r is not an instance of part %r'
                            % (membrane_instance, membrane_part))

    if require_removal:
        removal_record = find_removal_record(deck, membrane_instance=membrane_instance)
        removal_nodes = {label for instance, label in
                         deck.resolve_nset(removal_record.rows[0].target)
                         if instance == membrane_instance}
        removal_lines = [removal_record.keyword_line, removal_record.data_end_line]
        removal_row = removal_record.rows[0]
        removal_name = removal_record.name
    else:
        if not removal_spec:
            raise ContractError('require_removal=False needs removal_spec')
        removal_nodes = {int(label) for label in removal_spec['nodes']}
        removal_lines = removal_spec.get('line_range')
        removal_row = None
        removal_name = removal_spec.get('bc_name', REMOVAL_BC_NAME)

    perimeter = membrane_boundary_nodes(part)
    if not removal_nodes:
        raise ContractError('removal node set is empty')
    if not removal_nodes <= perimeter:
        raise ContractError('%d removal nodes are not on the membrane perimeter: %s'
                            % (len(removal_nodes - perimeter),
                               sorted(removal_nodes - perimeter)[:20]))

    # Patch clouds: every distributed coupling surface must be membrane nodes.
    patch_clouds: Dict[str, dict] = {}
    patch_union: Set[Tuple[str, int]] = set()
    for coupling in deck.couplings:
        nodes = deck.surface_nodes(coupling['surface'])
        instances = {instance for instance, _ in nodes}
        if instances != {membrane_instance}:
            raise ContractError('coupling %r surface %r is not confined to %r'
                                % (coupling['name'], coupling['surface'], membrane_instance))
        patch_clouds[coupling['name']] = {
            'surface': coupling['surface'],
            'nodes': _qualified_sort(nodes),
            'node_count': len(nodes),
        }
        patch_union.update(nodes)
    if not patch_clouds:
        raise ContractError('no distributing couplings found; cable support contract is undefined')
    removal_qualified = {(membrane_instance, label) for label in removal_nodes}
    removal_patch = sorted(removal_qualified & patch_union)
    if not removal_patch:
        raise ContractError('edge U3 set does not touch any patch cloud; contract is suspicious')

    # Outer cable ends: sets named *ENDSET referenced by *Boundary with U1..U3.
    anchor_sets: Dict[str, dict] = {}
    anchor_union: Set[Tuple[str, int]] = set()
    for record in deck.boundaries:
        for row in record.rows:
            target = row.target
            set_name = target.split('.', 1)[1] if '.' in target else target
            if not re.match(r'^CABLE_.*_ENDSET$', set_name):
                continue
            nodes = deck.resolve_nset(target)
            if not nodes:
                raise ContractError('anchor set %r is empty' % target)
            if any(instance == membrane_instance for instance, _ in nodes):
                raise ContractError('anchor set %r contains membrane nodes' % target)
            detail = anchor_sets.setdefault(target, {
                'instance': sorted({instance for instance, _ in nodes}),
                'nodes': _qualified_sort(nodes),
                'rows': [],
            })
            detail['rows'].append({'scope': record.scope, 'dof1': row.dof1,
                                   'dof2': row.dof2, 'value': row.value,
                                   'line': row.line_no})
            anchor_union.update(nodes)
    if not anchor_sets:
        raise ContractError('no CABLE_*_ENDSET boundary records found')
    for target, detail in anchor_sets.items():
        covered = set()
        for row in detail['rows']:
            covered.update(range(row['dof1'], row['dof2'] + 1))
        if not {1, 2, 3} <= covered:
            raise ContractError('anchor set %r does not have U1/U2/U3 restraints' % target)
    anchor_overlap = sorted(removal_qualified & anchor_union)
    if anchor_overlap:
        raise ContractError('removal nodes overlap outer anchors: %s' % anchor_overlap[:20])

    # Coupling reference points (RP) and tie surfaces are preserved verbatim.
    coupling_refs = {}
    for coupling in deck.couplings:
        nodes = deck.resolve_nset(coupling['ref_node'])
        coupling_refs[coupling['name']] = {
            'ref_node': coupling['ref_node'],
            'nodes': _qualified_sort(nodes),
            'distributing': coupling['distributing'],
        }

    # Initial stress blocks, frozen exactly as written.
    initial_stress = []
    for block in deck.initial_conditions:
        if block['type'].upper() != 'STRESS':
            continue
        rows = []
        for text in block['rows']:
            tokens = _split_csv(text)
            if not tokens or not tokens[0]:
                raise ContractError('malformed initial stress row: %r' % text)
            target = tokens[0]
            values = [float(token) for token in tokens[1:] if token]
            elements = deck.resolve_elset(target)
            rows.append({
                'target': target,
                'values': values,
                'element_instances': sorted({instance for instance, _ in elements}),
                'element_count': len(elements),
            })
        initial_stress.append({'type': block['type'], 'keyword_line': block['keyword_line'],
                               'rows': rows})
    if not initial_stress:
        raise ContractError('no *Initial Conditions, type=STRESS blocks found')

    # Mesh / seed freeze.
    mesh = _mesh_summary(part)
    seed = {'initial_stress': initial_stress, 'reference_geometry': None}
    if reference_geometry is not None:
        reference_geometry = Path(reference_geometry)
        if not reference_geometry.exists():
            raise ContractError('reference geometry %s does not exist' % reference_geometry)
        import numpy as np
        geometry = np.load(reference_geometry)
        labels = [int(v) for v in geometry['node_labels']]
        if len(labels) != len(set(labels)):
            raise ContractError('reference geometry has duplicate node labels')
        if set(labels) != set(part['nodes']):
            raise ContractError('reference geometry label set differs from membrane part')
        coords = geometry['node_xyz_m']
        order = {label: index for index, label in enumerate(labels)}
        max_delta = 0.0
        for label, xyz in part['nodes'].items():
            expected = apply_instance_transform(deck.instances[membrane_instance], xyz)
            actual = coords[order[label]]
            max_delta = max(max_delta, max(abs(expected[i] - float(actual[i])) for i in range(3)))
        element_rows = []
        for key in ('S8R5', 'STRI65'):
            if 'connectivity_' + key in geometry.files:
                for row in geometry['connectivity_' + key]:
                    element_rows.append(tuple(int(v) for v in row))
        deck_rows = sorted(conn for _, _, conn in part['elements'])
        if sorted(element_rows) != deck_rows:
            raise ContractError('reference geometry connectivity differs from the deck')
        seed['reference_geometry'] = {
            'path': str(reference_geometry),
            'sha256': sha256_file(reference_geometry),
            'node_count': len(labels),
            'max_reference_coordinate_delta_m': max_delta,
            'coordinate_delta_gate': 'diagnostic_only',
            'coordinate_delta_note': ('stored geometry may be a preloaded state; labels and '
                                      'connectivity are gated, absolute coordinates are not'),
            'element_rows': len(element_rows),
        }

    ledger = effective_boundary_ledger(deck)
    removal_keys = {(membrane_instance, label, 3) for label in removal_nodes}
    if require_removal:
        remaining = [entry for entry in ledger
                     if (entry['instance'], entry['label'], entry['dof']) in removal_keys
                     and entry['line'] != removal_record.keyword_line]
        if remaining:
            raise ContractError('direct U3 is also declared by another record: %s' % remaining[:5])
    else:
        leftover = [entry for entry in ledger
                    if (entry['instance'], entry['label'], entry['dof']) in removal_keys]
        if leftover:
            raise ContractError('derived deck still restrains membrane-edge U3: %s'
                                % leftover[:5])

    op_new = [r.keyword_line for r in deck.boundaries if r.op == 'new']
    amplitude_on_boundary = [r.keyword_line for r in deck.boundaries if r.amplitude]
    if op_new:
        raise ContractError('*Boundary, OP=NEW is not allowed in this model family: lines %s' % op_new)
    if amplitude_on_boundary:
        raise ContractError('amplitude on *Boundary is not allowed: lines %s' % amplitude_on_boundary)
    if deck.amplitudes:
        raise ContractError('*Amplitude blocks are not allowed in this model family')
    if deck.transforms:
        raise ContractError('*Transform is not allowed in this model family')
    if deck.restart_read:
        raise ContractError('*Restart, read is not allowed')
    if deck.unexpected_constraints:
        raise ContractError('unexpected constraint keyword(s): %s'
                            % [(block.name, block.keyword_line)
                               for block in deck.unexpected_constraints])

    contract = {
        'schema': 'fixed-anchor-support-contract/v1',
        'support_model': SUPPORT_MODEL,
        'case': case_id,
        'source': {'path': str(Path(source)), 'sha256': sha256_file(Path(source)),
                   'bytes': Path(source).stat().st_size},
        'membrane': {'part': membrane_part, 'instance': membrane_instance,
                     'nodes': len(part['nodes']), 'elements': len(part['elements'])},
        'removal': {
            'bc_name': removal_name,
            'target_set': removal_row.target if removal_row else removal_spec.get('target_set'),
            'dof': [3, 3],
            'line_range': removal_lines,
            'nodes': sorted(removal_nodes),
            'node_count': len(removal_nodes),
            'instance_qualified_parent': membrane_instance,
        },
        'perimeter': {
            'nodes': sorted(perimeter),
            'node_count': len(perimeter),
            'removal_is_subset': True,
            'perimeter_outside_removal': sorted(perimeter - removal_nodes),
        },
        'patch_clouds': patch_clouds,
        'patch_union_count': len(patch_union),
        'removal_patch_intersection': _qualified_sort(removal_patch),
        'outer_anchors': anchor_sets,
        'anchor_union_count': len(anchor_union),
        'anchor_removal_intersection': [],
        'constraints': {
            'couplings': [{'name': c['name'], 'ref_node': c['ref_node'],
                           'surface': c['surface'],
                           'distributing': c['distributing'],
                           'keyword_line': c['keyword_line']}
                          for c in deck.couplings],
            'coupling_refs': coupling_refs,
            'ties': deck.ties,
            'surfaces': deck.surfaces,
        },
        'boundary_records': [
            {'scope': r.scope, 'name': r.name, 'keyword_line': r.keyword_line,
             'data_end_line': r.data_end_line, 'op': r.op, 'amplitude': r.amplitude,
             'rows': [{'target': row.target, 'dof1': row.dof1, 'dof2': row.dof2,
                       'value': row.value, 'line': row.line_no} for row in r.rows],
             'resolved': _qualified_sort({node for row in r.rows
                                          for node in deck.resolve_nset(row.target)})}
            for r in deck.boundaries
        ],
        'effective_boundary_ledger': ledger,
        'initial_stress': initial_stress,
        'materials': deck.materials,
        'sections': deck.sections,
        'instance_transforms': {
            name: {'part': record['part'], 'transform': instance_transform(record),
                   'raw': record['transform_data'],
                   'orthonormal': _orthonormal_check(instance_transform(record)['rotation'])}
            for name, record in deck.instances.items()
        },
        'mesh': mesh,
        'seed': seed,
        'guards': {
            'removal_record_count': 1 if require_removal else 0,
            'removal_subset_of_perimeter': True,
            'removal_anchor_intersection_empty': True,
            'removal_patch_intersection_nonempty': bool(removal_patch),
            'anchors_translational_fix_complete': True,
            'no_include': True,
            'no_boundary_op_new': True,
            'no_boundary_amplitude': True,
            'no_spring_or_dashpot': not deck.spring_blocks,
            'no_transform': not deck.transforms,
            'no_restart_read': not deck.restart_read,
            'no_unexpected_constraints': not deck.unexpected_constraints,
            'membrane_transform_identity': (
                instance_transform(deck.instances[membrane_instance])['rotation'] ==
                [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
                and instance_transform(deck.instances[membrane_instance])['translation'] ==
                [0.0, 0.0, 0.0]
                and instance_transform(deck.instances[membrane_instance])['point'] ==
                [0.0, 0.0, 0.0]),
        },
    }
    if extra:
        contract['inputs'] = extra
    contract['contract_sha256'] = canonical_sha256(contract)
    return contract


def write_json(path: Path, payload) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=False) + '\n',
                    encoding='utf-8', newline='\n')


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--case', required=True)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--reference-geometry', type=Path)
    parser.add_argument('--require-removal', action='store_true', default=True)
    args = parser.parse_args(argv)
    contract = build_support_contract(args.source, args.case,
                                      reference_geometry=args.reference_geometry,
                                      require_removal=args.require_removal)
    write_json(args.out, contract)
    print(json.dumps({'case': args.case, 'removal_nodes': contract['removal']['node_count'],
                      'perimeter_nodes': contract['perimeter']['node_count'],
                      'patch_intersection': len(contract['removal_patch_intersection']),
                      'contract_sha256': contract['contract_sha256']}, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
