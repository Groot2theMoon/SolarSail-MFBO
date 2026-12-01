"""Post-processing integrator for fixed-direction current-area traction.

This module does not generate CLOADs or run an external equilibrium loop.  It
integrates the uniform global-direction traction over the *current* membrane
surface represented by S8R5/STRI65 shape functions, and reports the current
area, centroid, resultant force, and moment about a frozen global origin.

The result is used only to screen a completed Abaqus state.  Missing geometry,
missing state coordinates, or missing surface membership are errors, not zero
loads.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, Iterable, Optional, Sequence, Tuple

import numpy as np

import support_contract as sc
from vendor import srp_load_kernel as kernel

SCHEMA = 'fixed-direction-current-area-traction/v1'
LOAD_MODEL = 'fixed_direction_current_area_v1'
QUADRATURE_RELATIVE_TOLERANCE = 1e-4


class TractionError(ValueError):
    pass


def _fail(message: str) -> None:
    raise TractionError(message)


def _unit(vector: Sequence[float], where: str) -> np.ndarray:
    array = np.asarray(vector, dtype=float)
    if array.shape != (3,) or not np.all(np.isfinite(array)):
        _fail('%s must be three finite components' % where)
    norm = float(np.linalg.norm(array))
    if not math.isclose(norm, 1.0, rel_tol=0.0, abs_tol=1e-12):
        _fail('%s must be a unit vector, got norm %.17g' % (where, norm))
    return array


def _finite_point(vector: Sequence[float], where: str) -> np.ndarray:
    array = np.asarray(vector, dtype=float)
    if array.shape != (3,) or not np.all(np.isfinite(array)):
        _fail('%s must be three finite components' % where)
    return array


def load_geometry(geometry_path: Path) -> dict:
    z = np.load(Path(geometry_path))
    labels = np.asarray(z['node_labels'], dtype=np.int64)
    coords = np.asarray(z['node_xyz_m'], dtype=np.float64)
    if labels.ndim != 1 or len(labels) != len(set(int(v) for v in labels)):
        _fail('geometry node labels are missing or duplicated')
    if coords.shape != (len(labels), 3) or not np.all(np.isfinite(coords)):
        _fail('geometry coordinates have the wrong shape or non-finite values')
    order = {int(label): index for index, label in enumerate(labels)}
    elements = []
    for etype in ('S8R5', 'STRI65'):
        conn_key = 'connectivity_' + etype
        if conn_key not in z.files:
            continue
        conn = np.asarray(z[conn_key], dtype=np.int64)
        if conn.size == 0:
            continue
        edata = np.asarray(z['element_labels_' + etype], dtype=np.int64)
        signs = np.asarray(z['face_sign_' + etype], dtype=np.int8)
        if len(edata) != len(conn) or len(signs) != len(conn):
            _fail('geometry %s element arrays differ in length' % etype)
        expected = 8 if etype == 'S8R5' else 6
        for eid, row, sign in zip(edata, conn, signs):
            if len(row) != expected:
                _fail('geometry %s element %d has %d nodes, expected %d'
                      % (etype, eid, len(row), expected))
            if int(sign) not in (-1, 1):
                _fail('geometry %s element %d has face sign %r' % (etype, eid, sign))
            for label in row:
                if int(label) not in order:
                    _fail('geometry %s element %d references missing node %d'
                          % (etype, eid, label))
            elements.append({'id': int(eid), 'type': etype,
                             'labels': tuple(int(v) for v in row), 'sign': int(sign)})
    if not elements:
        _fail('geometry has no S8R5/STRI65 elements')
    return {'labels': labels, 'coords': coords, 'order': order, 'elements': elements}


def _state_coordinates(geometry: dict, state_path: Path, step: str, instance: str) -> dict:
    z = np.load(Path(state_path))
    labels_key = 'labels__%s' % instance
    if labels_key not in z.files:
        _fail('state lacks %s' % labels_key)
    state_labels = np.asarray(z[labels_key], dtype=np.int64)
    if state_labels.ndim != 1 or len(state_labels) != len(set(int(v) for v in state_labels)):
        _fail('state labels are missing or duplicated')
    if set(int(v) for v in state_labels) != set(int(v) for v in geometry['labels']):
        _fail('state labels differ from the geometry labels')
    order = {int(label): index for index, label in enumerate(state_labels)}
    coord_key = 'terminal__%s__%s__COORD' % (step, instance)
    u_key = 'terminal__%s__%s__U' % (step, instance)
    if coord_key in z.files:
        coord = np.asarray(z[coord_key], dtype=np.float64)
        if coord.shape != (len(state_labels), 3) or not np.all(np.isfinite(coord)):
            _fail('state COORD has the wrong shape or non-finite values')
        source = 'COORD'
        coords = np.asarray([coord[order[int(label)]] for label in geometry['labels']],
                            dtype=np.float64)
    elif u_key in z.files:
        u = np.asarray(z[u_key], dtype=np.float64)
        if u.shape != (len(state_labels), 3) or not np.all(np.isfinite(u)):
            _fail('state U has the wrong shape or non-finite values')
        source = 'base+U'
        coords = np.asarray([geometry['coords'][geometry['order'][int(label)]]
                             + u[order[int(label)]] for label in geometry['labels']],
                            dtype=np.float64)
    else:
        _fail('state has neither COORD nor U for %s/%s' % (step, instance))
    return {'coords': coords, 'source': source}


def _quadrature(etype: str, rule: str):
    if etype == 'S8R5':
        return kernel._quad_shape, kernel._quad_points(rule)
    if etype == 'STRI65':
        return kernel._tri_shape, kernel.TRI_RULES[rule]
    _fail('unsupported element type %r' % etype)


def _integrate(nodes: dict, elements: list, q: float, direction: np.ndarray,
               origin: np.ndarray, rule: str) -> dict:
    area = 0.0
    first_moment = np.zeros(3)
    moment = np.zeros(3)
    for element in elements:
        shape, points = _quadrature(element['type'], rule)
        xyz = np.asarray([nodes[label] for label in element['labels']], dtype=np.float64)
        for point in points:
            xi, eta, weight = point[0], point[1], point[2]
            values, dx, dy = shape(xi, eta)
            cross = np.cross(dx @ xyz, dy @ xyz)
            jac = float(np.linalg.norm(cross))
            if not jac > 0.0:
                _fail('degenerate element %d at quadrature point' % element['id'])
            darea = weight * jac
            X = values @ xyz
            area += darea
            first_moment += X * darea
            moment += np.cross(X - origin, q * direction * darea)
    if not area > 0.0:
        _fail('current surface area is zero')
    force = q * direction * area
    return {'area_m2': area, 'centroid_m': first_moment / area,
            'force_N': force, 'moment_Nm': moment}


def evaluate(nodes: Dict[int, Sequence[float]], elements: Sequence[dict],
             surface_element_labels: Iterable[int], q_Pa: float,
             direction_global: Sequence[float],
             reference_point_global: Sequence[float] = (0.0, 0.0, 0.0),
             relative_tolerance: float = QUADRATURE_RELATIVE_TOLERANCE) -> dict:
    """Integrate a uniform fixed-direction traction over the current surface."""
    q = float(q_Pa)
    if not math.isfinite(q) or q <= 0.0:
        _fail('traction magnitude must be positive and finite')
    direction = _unit(direction_global, 'traction direction_global')
    origin = _finite_point(reference_point_global, 'reference_point_global')
    ordered = sorted({int(element['id']): element for element in elements}.items())
    if len(ordered) != len(elements):
        _fail('duplicate element labels in the connectivity list')
    all_labels = {int(element['id']) for element in elements}
    surface = {int(value) for value in surface_element_labels}
    if not surface:
        _fail('surface element membership is empty')
    if surface != all_labels:
        missing = sorted(all_labels - surface)
        extra = sorted(surface - all_labels)
        _fail('surface membership differs from the connectivity list; '
              'missing=%s extra=%s' % (missing[:10], extra[:10]))
    nodes_map = {int(label): np.asarray(value, dtype=np.float64) for label, value in nodes.items()}
    for element in elements:
        for label in element['labels']:
            if int(label) not in nodes_map:
                _fail('element %d references missing node %d' % (element['id'], label))
            if not np.all(np.isfinite(nodes_map[int(label)])):
                _fail('node %d has non-finite coordinates' % label)
    main = _integrate(nodes_map, elements, q, direction, origin, 'main')
    check = _integrate(nodes_map, elements, q, direction, origin, 'check')
    area_delta = abs(main['area_m2'] - check['area_m2']) / max(main['area_m2'], 1e-30)
    moment_norm = float(np.linalg.norm(check['moment_Nm']))
    moment_absolute_delta = float(np.linalg.norm(
        main['moment_Nm'] - check['moment_Nm']))
    force_length_scale = (abs(float(q)) * check['area_m2']
                          * math.sqrt(check['area_m2']))
    moment_scale = max(moment_norm, force_length_scale, 1e-30)
    moment_delta = moment_absolute_delta / moment_scale
    quadrature_ok = (area_delta <= relative_tolerance
                     and moment_delta <= relative_tolerance)
    return {
        'schema': SCHEMA,
        'load_model': LOAD_MODEL,
        'status': 'ok' if quadrature_ok else 'quadrature-mismatch',
        'screening_usable': bool(quadrature_ok),
        'q_Pa': q,
        'direction_global': [float(v) for v in direction],
        'reference_point_global': [float(v) for v in origin],
        'area_current_m2': main['area_m2'],
        'area_centroid_m': [float(v) for v in main['centroid_m']],
        'force_N': [float(v) for v in main['force_N']],
        'moment_Nm': [float(v) for v in main['moment_Nm']],
        'element_count': len(elements),
        'surface_element_labels': sorted(surface),
        'quadrature': {
            'main_area_m2': main['area_m2'], 'check_area_m2': check['area_m2'],
            'area_relative_delta': area_delta,
            'moment_absolute_delta_Nm': moment_absolute_delta,
            'moment_scale_Nm': moment_scale,
            'moment_force_length_scale_Nm': force_length_scale,
            'moment_relative_delta': moment_delta,
            'relative_tolerance': relative_tolerance,
            'usable': bool(quadrature_ok),
            'rule_main': 'main', 'rule_check': 'check',
        },
        'note': ('fixed-direction uniform traction integrated over the current surface; '
                 'screening is blocked if main/check quadrature disagreement exceeds '
                 'the frozen tolerance'),
    }


def evaluate_state(geometry_path: Path, state_path: Path, contract: dict, step: str,
                   reference_point_global: Optional[Sequence[float]] = None) -> dict:
    traction = contract.get('traction', {})
    surface = traction.get('surface', {})
    labels = [int(value) for value in surface.get('element_labels', [])]
    if not labels:
        _fail('contract traction surface has no element membership')
    geometry = load_geometry(geometry_path)
    geometry_labels = {int(element['id']) for element in geometry['elements']}
    if set(labels) != geometry_labels:
        _fail('contract surface membership differs from the geometry element labels')
    geometry_sha256 = sc.sha256_file(Path(geometry_path))
    frozen = contract.get('base_geometry')
    if frozen is not None and geometry_sha256 != frozen.get('sha256'):
        _fail('geometry differs from the frozen base_geometry')
    current = _state_coordinates(geometry, state_path, step,
                                 contract['membrane']['instance'])
    if current['source'] == 'base+U' and (
            frozen is None or geometry_sha256 != frozen.get('sha256')):
        _fail('U-only current coordinates require the frozen base_geometry')
    nodes = {int(label): current['coords'][geometry['order'][int(label)]]
             for label in geometry['labels']}
    origin = (reference_point_global if reference_point_global is not None
              else traction.get('reference_point_global'))
    if origin is None:
        _fail('traction reference point is not frozen')
    quadrature = traction.get('quadrature', {})
    result = evaluate(nodes, geometry['elements'], labels,
                      traction.get('magnitude_Pa'), traction.get('direction_global'),
                      origin,
                      relative_tolerance=float(quadrature.get(
                          'relative_tolerance', QUADRATURE_RELATIVE_TOLERANCE)))
    result.update({
        'step': step,
        'coordinate_source': current['source'],
        'state_path': str(state_path),
        'state_sha256': sc.sha256_file(Path(state_path)),
        'geometry_path': str(geometry_path),
        'geometry_sha256': geometry_sha256,
        'surface_sha256': sc.canonical_sha256({
            'surface': surface, 'element_labels': sorted(labels)}),
        'load_model': contract.get('load_model', LOAD_MODEL),
    })
    return result


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geometry', required=True, type=Path)
    parser.add_argument('--state', required=True, type=Path)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--step', required=True)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args(argv)
    contract = json.loads(args.contract.read_text(encoding='utf-8'))
    result = evaluate_state(args.geometry, args.state, contract, args.step)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8',
                        newline='\n')
    print(json.dumps(result, indent=2)[:4000])
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
