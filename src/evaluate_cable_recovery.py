"""Area-weighted shape and cable/patch metrics for ACT states.

The shape metric integrates the squared fixed-direction displacement difference
over the reference surface with the same quadratic shell shape functions used
by the SRP kernel.  Node-count weighting and best-fit rigid alignment are not
used.  Missing cable or patch fields are reported as unavailable.

The exported U/COORD NPZ is treated as a field snapshot, not as a complete
restart state.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, Iterable, Optional, Sequence

import numpy as np

import support_contract as sc
from vendor import srp_load_kernel as kernel

DEFAULT_COMPONENTS = ('S11', 'S22', 'S33', 'S12', 'S13', 'S23')


class EvaluationError(ValueError):
    pass


def _fail(message: str) -> None:
    raise EvaluationError(message)


def _load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _write_json(path: Path, payload) -> None:
    sc.write_json(path, payload)


def _geometry(geometry_path: Path) -> dict:
    z = np.load(Path(geometry_path))
    labels = np.asarray(z['node_labels'], dtype=np.int64)
    coords = np.asarray(z['node_xyz_m'], dtype=np.float64)
    if labels.ndim != 1 or len(labels) != len(set(int(v) for v in labels)):
        _fail('geometry labels are missing or duplicated')
    if coords.shape != (len(labels), 3):
        _fail('geometry coordinates have the wrong shape')
    order = {int(label): index for index, label in enumerate(labels)}
    elements = []
    for etype, key in (('S8R5', 'S8R5'), ('STRI65', 'STRI65')):
        conn_key = 'connectivity_' + key
        if conn_key not in z.files:
            continue
        conn = np.asarray(z[conn_key], dtype=np.int64)
        if conn.size == 0:
            continue
        edata = np.asarray(z['element_labels_' + key], dtype=np.int64)
        signs = np.asarray(z['face_sign_' + key], dtype=np.int8)
        if len(edata) != len(conn) or len(signs) != len(conn):
            _fail('geometry %s element array lengths differ' % etype)
        for eid, row, sign in zip(edata, conn, signs):
            if int(sign) not in (-1, 1):
                _fail('geometry %s element %d has face sign %r' % (etype, eid, sign))
            for label in row:
                if int(label) not in order:
                    _fail('geometry %s element %d references missing node %d'
                          % (etype, eid, label))
            elements.append({'id': int(eid), 'type': etype,
                             'labels': tuple(int(v) for v in row),
                             'sign': int(sign)})
    if not elements:
        _fail('geometry has no supported shell elements')
    return {'labels': labels, 'coords': coords, 'order': order, 'elements': elements}


def _state_field(state_path: Path, step: str, instance: str) -> dict:
    z = np.load(Path(state_path))
    labels_key = 'labels__%s' % instance
    u_key = 'terminal__%s__%s__U' % (step, instance)
    coord_key = 'terminal__%s__%s__COORD' % (step, instance)
    if labels_key not in z.files:
        _fail('state lacks %s' % labels_key)
    labels = np.asarray(z[labels_key], dtype=np.int64)
    if labels.ndim != 1 or len(labels) != len(set(int(v) for v in labels)):
        _fail('state labels are missing or duplicated')
    u = np.asarray(z[u_key], dtype=np.float64) if u_key in z.files else None
    coord = np.asarray(z[coord_key], dtype=np.float64) if coord_key in z.files else None
    if u is None and coord is None:
        _fail('state has neither U nor COORD for %s/%s' % (step, instance))
    if u is not None and (u.shape != (len(labels), 3) or not np.all(np.isfinite(u))):
        _fail('state U has the wrong shape or non-finite values')
    if coord is not None and (coord.shape != (len(labels), 3)
                              or not np.all(np.isfinite(coord))):
        _fail('state COORD has the wrong shape or non-finite values')
    return {'labels': labels, 'u': u, 'coord': coord}


def _coordinates(base: dict, state: dict) -> np.ndarray:
    if set(int(v) for v in state['labels']) != set(int(v) for v in base['labels']):
        _fail('state labels differ from the reference geometry')
    state_order = {int(label): index for index, label in enumerate(state['labels'])}
    if state['coord'] is not None:
        return np.asarray([state['coord'][state_order[int(label)]]
                           for label in base['labels']], dtype=np.float64)
    return np.asarray([base['coords'][base['order'][int(label)]]
                       + state['u'][state_order[int(label)]]
                       for label in base['labels']], dtype=np.float64)


def _quadrature(etype: str):
    if etype == 'S8R5':
        return kernel._quad_shape, kernel._quad_points('main')
    if etype == 'STRI65':
        return kernel._tri_shape, kernel.TRI_RULES['main']
    _fail('unsupported element type %r' % etype)


def _element_points(element: dict, coords: np.ndarray, order: dict) -> np.ndarray:
    return np.asarray([coords[order[int(label)]] for label in element['labels']],
                      dtype=np.float64)


def _element_selected(element: dict, patch_nodes: Optional[set], rule: str) -> bool:
    if not patch_nodes:
        return True
    present = sum(1 for label in element['labels'] if label in patch_nodes)
    if rule == 'all':
        return present == len(element['labels'])
    if rule == 'any':
        return present > 0
    _fail('patch_rule must be "all" or "any"')


def shape_error(reference_geometry: Path, reference_state: Path, current_state: Path,
                reference_step: str, current_step: str,
                instance: str = 'MEMBRANE-1', normal: Sequence[float] = (0.0, 0.0, 1.0),
                patch_nodes: Optional[Iterable[int]] = None,
                patch_rule: str = 'all') -> dict:
    base = _geometry(reference_geometry)
    ref = _state_field(reference_state, reference_step, instance)
    cur = _state_field(current_state, current_step, instance)
    ref_coords = _coordinates(base, ref)
    cur_coords = _coordinates(base, cur)
    n = np.asarray(normal, dtype=float)
    norm = float(np.linalg.norm(n))
    if not norm > 0.0:
        _fail('normal has zero length')
    n = n / norm
    patch = set(int(v) for v in patch_nodes) if patch_nodes is not None else None
    total = 0.0
    area = 0.0
    maximum = 0.0
    location = None
    used = 0
    for element in base['elements']:
        if not _element_selected(element, patch, patch_rule):
            continue
        used += 1
        shape, points = _quadrature(element['type'])
        xyz_ref = _element_points(element, ref_coords, base['order'])
        xyz_cur = _element_points(element, cur_coords, base['order'])
        for index, point in enumerate(points):
            xi, eta, weight = point[0], point[1], point[2]
            values, dx, dy = shape(xi, eta)
            jac = float(np.linalg.norm(np.cross(dx @ xyz_ref, dy @ xyz_ref)))
            if not jac > 0.0:
                _fail('degenerate reference element %d' % element['id'])
            X = values @ xyz_ref
            x = values @ xyz_cur
            difference = x - X
            value = abs(float(np.dot(difference, n)))
            darea = weight * jac
            total += value * value * darea
            area += darea
            if value > maximum:
                maximum = value
                location = {'element': element['id'], 'quadrature': index,
                            'reference_xyz_m': [float(v) for v in X]}
    if not used:
        _fail('no elements matched the requested patch')
    if not area > 0.0:
        _fail('reference area is zero')
    return {'status': 'ok', 'rms_m': math.sqrt(total / area),
            'max_abs_m': maximum, 'max_location': location,
            'area_m2': area, 'element_count': used,
            'normal': [float(v) for v in n],
            'reference_step': reference_step, 'current_step': current_step,
            'patch_rule': patch_rule,
            'note': 'fixed-direction area-weighted RMS; no rigid alignment'}


def global_tilt(reference_geometry: Path, current_state: Path, current_step: str,
                instance: str = 'MEMBRANE-1',
                normal: Sequence[float] = (0.0, 0.0, 1.0)) -> dict:
    base = _geometry(reference_geometry)
    cur = _state_field(current_state, current_step, instance)
    cur_coords = _coordinates(base, cur)
    n = np.asarray(normal, dtype=float)
    n = n / float(np.linalg.norm(n))
    area_vector = np.zeros(3)
    area = 0.0
    for element in base['elements']:
        shape, points = _quadrature(element['type'])
        xyz = _element_points(element, cur_coords, base['order'])
        for point in points:
            xi, eta, weight = point[0], point[1], point[2]
            _, dx, dy = shape(xi, eta)
            cross = np.cross(dx @ xyz, dy @ xyz)
            jac = float(np.linalg.norm(cross))
            if not jac > 0.0:
                _fail('degenerate current element %d' % element['id'])
            area_vector += element['sign'] * cross * weight
            area += jac * weight
    magnitude = float(np.linalg.norm(area_vector))
    if not magnitude > 0.0 or not area > 0.0:
        _fail('current area vector is zero')
    mean_normal = area_vector / magnitude
    angle = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(mean_normal, n))))))
    return {'status': 'ok', 'area_m2': area,
            'mean_normal': [float(v) for v in mean_normal],
            'tilt_deg': angle,
            'projected_area_m2': abs(float(np.dot(area_vector, n))),
            'note': 'fixed-direction diagnostic; no best-fit alignment'}


def _first_positive(text: str):
    for token in str(text).replace(',', ' ').split():
        try:
            value = float(token)
        except ValueError:
            continue
        if value > 0.0:
            return value
    return None


def _cable_area(deck: sc.Deck, instance: str) -> tuple:
    if instance not in deck.instances:
        return None, 'instance not in deck'
    part = deck.parts[deck.instances[instance]['part']]
    candidates = []
    for section in part.get('sections', []):
        if section.get('type') != 'solid section':
            continue
        elset = section.get('params', {}).get('elset')
        if elset in part.get('elsets', {}) and part['elsets'][elset]:
            area = _first_positive((section.get('rows') or [''])[0])
            if area is None:
                return None, 'section %r has no positive area' % elset
            candidates.append(area)
    if not candidates:
        return None, 'no solid section matches this cable part'
    distinct = {float('%.17g' % value) for value in candidates}
    if len(distinct) != 1:
        return None, 'multiple section areas in one part: %s' % sorted(distinct)
    return candidates[0], 'solid section'


def _element_field(state_path: Path, step: str, instance: str, field: str) -> dict:
    z = np.load(Path(state_path))
    key = 'terminal__%s__%s__%s' % (step, instance, field)
    values_key = key + '__values'
    labels_key = key + '__element_labels'
    points_key = key + '__integration_points'
    if values_key not in z.files or labels_key not in z.files:
        return {'available': False, 'reason': 'field absent'}
    values = np.asarray(z[values_key], dtype=np.float64)
    labels = np.asarray(z[labels_key], dtype=np.int64)
    points = np.asarray(z[points_key], dtype=np.int64) if points_key in z.files else None
    if values.ndim == 1:
        values = values.reshape(-1, 1)
    if len(labels) != len(values) or not np.all(np.isfinite(values)):
        return {'available': False, 'reason': 'field shape or finite check failed'}
    return {'available': True, 'values': values, 'element_labels': labels,
            'integration_points': points}


def cable_metrics(state_path: Path, step: str, contract: dict, deck_path: Path,
                  tension_margin_N: Optional[float] = None) -> dict:
    deck = sc.parse_deck(Path(deck_path))
    report = {}
    for end in contract['ends']:
        instance = end['instance']
        area, area_source = _cable_area(deck, instance)
        entry = {'instance': instance, 'area_m2': area,
                 'area_source': area_source, 'step': step}
        if area is None:
            entry.update({'available': False, 'reason': area_source})
            report[instance] = entry
            continue
        field = _element_field(state_path, step, instance, 'S')
        if not field['available']:
            entry.update({'available': False, 'reason': field['reason']})
            report[instance] = entry
            continue
        axial = field['values'][:, 0] * float(area)
        entry.update({
            'available': True,
            'axial_force_N': {'min': float(np.min(axial)),
                              'max': float(np.max(axial)),
                              'mean': float(np.mean(axial))},
            'element_labels': field['element_labels'].tolist(),
            'integration_points': (field['integration_points'].tolist()
                                   if field['integration_points'] is not None else None),
            'compression_detected': bool(np.min(axial) < 0.0),
            'compression_note': ('T3D2 compression is not a verified slack state; '
                                 'the first study is limited to the tensile regime'),
            'path_max_axial_N': None,
            'path_max_status': 'unavailable',
        })
        if tension_margin_N is not None:
            entry['tension_margin_N'] = float(tension_margin_N)
            entry['min_margin_N'] = float(np.min(axial) - float(tension_margin_N))
            entry['tension_gate_passed'] = bool(np.min(axial) >= float(tension_margin_N))
        else:
            entry['tension_margin_N'] = None
            entry['tension_gate_passed'] = None
        e_field = _element_field(state_path, step, instance, 'E')
        if e_field['available']:
            entry['min_e11'] = float(np.min(e_field['values'][:, 0]))
            entry['max_e11'] = float(np.max(e_field['values'][:, 0]))
            entry['strain_note'] = 'E11 is diagnostic only; slack gate uses axial force'
        report[instance] = entry
    return report


def _membrane_element_nodes(deck: sc.Deck, instance: str) -> Dict[int, tuple]:
    part = deck.parts[deck.instances[instance]['part']]
    return {int(label): tuple(int(v) for v in conn)
            for label, etype, conn in part['elements'] if etype == 'S8R5'}


def patch_stress_metrics(state_path: Path, step: str, contract: dict,
                         deck_path: Path, patch_nodes: Sequence[int],
                         patch_rule: str = 'all',
                         components: Optional[Sequence[str]] = None) -> dict:
    deck = sc.parse_deck(Path(deck_path))
    instance = contract['membrane']['instance']
    element_nodes = _membrane_element_nodes(deck, instance)
    field = _element_field(state_path, step, instance, 'S')
    if not field['available']:
        return {'available': False, 'reason': field['reason'],
                'patch_rule': patch_rule}
    patch = set(int(v) for v in patch_nodes)
    selected = {int(eid) for eid, labels in element_nodes.items()
                if _element_selected({'labels': labels}, patch, patch_rule)}
    if not selected:
        return {'available': False, 'reason': 'no membrane elements matched the patch',
                'patch_rule': patch_rule}
    mask = np.asarray([int(label) in selected for label in field['element_labels']],
                      dtype=bool)
    if not np.any(mask):
        return {'available': False, 'reason': 'state lacks selected patch elements',
                'patch_rule': patch_rule}
    values = field['values'][mask]
    labels = field['element_labels'][mask]
    points = (field['integration_points'][mask]
              if field['integration_points'] is not None else None)
    width = values.shape[1]
    names = list(components) if components is not None else list(DEFAULT_COMPONENTS[:width])
    if len(names) != width:
        _fail('component name count does not match the stress component count')
    summary = {}
    for index, name in enumerate(names):
        column = values[:, index]
        maximum = int(np.argmax(column))
        minimum = int(np.argmin(column))
        summary[name] = {
            'min': float(column[minimum]), 'max': float(column[maximum]),
            'mean': float(np.mean(column)),
            'abs_max': float(np.max(np.abs(column))),
            'max_element': int(labels[maximum]),
            'max_integration_point': (int(points[maximum])
                                      if points is not None else None),
            'min_element': int(labels[minimum]),
        }
    return {'available': True, 'patch_rule': patch_rule,
            'patch_nodes': sorted(patch), 'element_count': len(selected),
            'value_count': int(len(values)), 'components': summary,
            'path_max_status': 'unavailable',
            'note': 'terminal element values; path maxima require an exporter series'}


def compare_states(reference_geometry: Path, reference_state: Path, reference_step: str,
                   states: Dict[str, Path], contract: dict, deck_path: Path,
                   patch_nodes: Optional[Sequence[int]] = None,
                   patch_rule: str = 'all',
                   normal: Sequence[float] = (0.0, 0.0, 1.0)) -> dict:
    screen = contract.get('screening', {}).get('cable_axial', {})
    margin = screen.get('tension_margin_N')
    report = {'schema': 'cable-actuation-evaluation/v1',
              'reference_step': reference_step,
              'states': {}, 'comparisons': {}}
    for stage, state_path in states.items():
        step = 'Step-%s' % stage
        shape = shape_error(reference_geometry, reference_state, state_path,
                            reference_step, step, contract['membrane']['instance'],
                            normal=normal, patch_nodes=patch_nodes, patch_rule=patch_rule)
        report['states'][stage] = {
            'state': str(state_path), 'step': step,
            'shape': shape,
            'tilt': global_tilt(reference_geometry, state_path, step,
                                contract['membrane']['instance'], normal),
            'cables': cable_metrics(state_path, step, contract, deck_path, margin),
            'patch_stress': (patch_stress_metrics(state_path, step, contract, deck_path,
                                                  patch_nodes, patch_rule)
                             if patch_nodes else {'available': False,
                                                  'reason': 'no patch nodes declared'}),
        }
    if 'ACT-H' in report['states'] and 'ACT-D' in report['states']:
        h = report['states']['ACT-H']['shape']['rms_m']
        d = report['states']['ACT-D']['shape']['rms_m']
        report['comparisons']['h_vs_d'] = {
            'shape_rms_h_m': h, 'shape_rms_d_m': d,
            'abs_difference_m': abs(h - d),
            'note': ('H is a numerical/step control, not a statistical error bound; '
                     'a small H-D difference means the defect effect is not resolvable '
                     'at this level'),
        }
    return report


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geometry', required=True, type=Path)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--deck', required=True, type=Path)
    parser.add_argument('--reference-state', required=True, type=Path)
    parser.add_argument('--reference-step', default='Step-ACT-N')
    parser.add_argument('--state', action='append', default=[],
                        help='STAGE=PATH; step is Step-STAGE')
    parser.add_argument('--patch-nodes', default='',
                        help='comma-separated membrane node labels')
    parser.add_argument('--patch-rule', choices=('all', 'any'), default='all')
    parser.add_argument('--normal', default='0,0,1')
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args(argv)
    contract = _load_json(args.contract)
    states = {}
    for item in args.state:
        if '=' not in item:
            parser.error('--state must be STAGE=PATH')
        stage, path = item.split('=', 1)
        states[stage] = Path(path)
    patch = [int(v) for v in args.patch_nodes.split(',') if v.strip()]
    normal = tuple(float(v) for v in args.normal.split(','))
    result = compare_states(args.geometry, args.reference_state, args.reference_step,
                            states, contract, args.deck,
                            patch_nodes=patch or None, patch_rule=args.patch_rule,
                            normal=normal)
    _write_json(args.out, result)
    print(json.dumps(result, indent=2)[:4000])
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
