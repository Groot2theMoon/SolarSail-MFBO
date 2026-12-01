"""Compare fixed-anchor responses without inventing optical acceptance gates.

Reported quantities:
* loaded-minus-hold membrane U3 change (total pressure-induced deformation);
* free-edge displacement (measured, never assumed zero);
* cable axial force from native S and the frozen section area;
* anchor RF resultants;
* optional optical useful thrust and moment from the pinned optical route.

The optical block is report-only.  Moment differences are absolute; a near-zero
moment is never used as a denominator.  Relative useful-thrust changes are
normalized by the fixed flat-sail force, not by another deformed state.
Between-BC-family differences are controlled comparisons of support condition,
not "pure SRP" or "clamp-only" effects.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

import support_contract as sc

PRESSURE = 4.56e-6
ABSORPTIVITY = 0.073744
REFLECTIVITY = 0.926256
# The optical route is optional and report-only.  These three modules are
# private diagnostic inputs, so this code-only publication does not bundle
# them.  Provide their directory explicitly via --audit-dir or
# FIXED_ANCHOR_AUDIT_DIR; the digests below are checked before import.
# sail_optics.py is also tracked at diagnostics/hf-native798-v1/sail_optics.py.
AUDIT_ENV = 'FIXED_ANCHOR_AUDIT_DIR'
AUDIT_SHA256 = 'f2117559515d2143ff9224893603ef9409f5417e540a845cb2ee52fb36165071'
SAIL_OPTICS_SHA256 = 'c9ddb8c385acaa4454575c910dcb07c905331196d2990687785a87722e48f083'
COMPARE_INTEGRATION_SHA256 = 'd3d31c4c007d4c0b73cdbac5cbfd7734e3dfdf815b12d0c344c63c09d3137b0f'


class CompareError(RuntimeError):
    pass


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _check_digest(path: Path, expected: str) -> None:
    actual = sha256_file(path)
    if actual != expected:
        raise CompareError('pinned source %s changed: %s != %s'
                           % (path, actual, expected))


def _resolve_audit_dir(audit_dir=None) -> Path:
    value = audit_dir if audit_dir is not None else os.environ.get(AUDIT_ENV)
    if not value:
        raise CompareError('optical comparison requires the pinned audit modules; '
                           'pass audit_dir or set %s' % AUDIT_ENV)
    path = Path(value)
    if not path.is_dir():
        raise CompareError('audit directory does not exist: %s' % path)
    return path


def _import_audit(audit_dir=None):
    audit_dir = _resolve_audit_dir(audit_dir)
    _check_digest(audit_dir / 'audit_optical_wrench.py', AUDIT_SHA256)
    _check_digest(audit_dir / 'sail_optics.py', SAIL_OPTICS_SHA256)
    _check_digest(audit_dir / 'compare_optical_integration.py', COMPARE_INTEGRATION_SHA256)
    if str(audit_dir) not in sys.path:
        sys.path.insert(0, str(audit_dir))
    import audit_optical_wrench  # noqa: E402
    return audit_optical_wrench


def flat_direction(ray):
    ray = np.asarray(ray, dtype=float)
    c = max(0.0, -float(np.dot((0.0, 0.0, 1.0), ray)))
    force = c * (ABSORPTIVITY * ray - 2.0 * REFLECTIVITY * c * np.array([0.0, 0.0, 1.0]))
    norm = float(np.linalg.norm(force))
    if norm <= 0.0:
        raise CompareError('flat-sail direction is undefined for this ray')
    return force / norm


def flat_sail_force(ray, reference_area_m2: float):
    """Analytic flat-sail force; used only to normalize useful-thrust changes."""
    ray = np.asarray(ray, dtype=float)
    c = max(0.0, -float(np.dot((0.0, 0.0, 1.0), ray)))
    force = (PRESSURE * c * (ABSORPTIVITY * ray
                             - 2.0 * REFLECTIVITY * c * np.array([0.0, 0.0, 1.0]))
             * float(reference_area_m2))
    return force


def build_mesh(geometry: Path, coords: dict) -> dict:
    z = np.load(geometry)
    mesh = {}
    for kind in ('S8R5', 'STRI65'):
        conn = z['connectivity_' + kind]
        signs = z['face_sign_' + kind].astype(np.int8)
        xyz = np.array([[coords[int(node)] for node in row] for row in conn], dtype=float)
        mesh[kind] = (xyz, signs)
    return mesh


def optical_wrench(geometry: Path, coords: dict, ray, transforms, route='v1',
                   audit_dir=None):
    audit = _import_audit(audit_dir)
    method, level = {'v1': ('v1', 0), 'q8': ('quadratic', 8),
                     'q12': ('quadratic', 12), 't16': ('tessellation', 16)}[route]
    mesh = build_mesh(geometry, coords)
    values, quality = audit.route_elements(
        mesh, {'normal': np.asarray(ray, dtype=float)}, transforms,
        (ABSORPTIVITY, REFLECTIVITY), method, level, direct=False)
    panels = audit.panel_loads(values[0])
    force, moment = audit.arrsum(panels)[:2]
    return {'force_N': (np.asarray(force) * PRESSURE).tolist(),
            'moment_Nm': (np.asarray(moment) * PRESSURE).tolist(),
            'useful_N': float(np.dot(np.asarray(force) * PRESSURE,
                                     flat_direction(ray))),
            'route': route,
            'quality': {key: {'points_per_panel_per_ray': value['points_per_panel_per_ray']}
                        for key, value in quality.items()}}


def _field(state, step: str, instance: str, field: str):
    z = np.load(state)
    labels = z.get('labels__%s' % instance)
    values = z.get('terminal__%s__%s__%s' % (step, instance, field))
    if labels is None or values is None:
        return None, None
    return np.asarray(labels, dtype=np.int64), np.asarray(values, dtype=np.float64)


def _element_field(state, step: str, instance: str, field: str):
    z = np.load(state)
    labels = z.get('terminal__%s__%s__%s__element_labels' % (step, instance, field))
    values = z.get('terminal__%s__%s__%s__values' % (step, instance, field))
    if labels is None or values is None:
        return None, None
    return np.asarray(labels, dtype=np.int64), np.asarray(values, dtype=np.float64)


def _join(labels, values, target_labels, column=None):
    order = {int(label): index for index, label in enumerate(labels)}
    missing = [label for label in target_labels if int(label) not in order]
    if missing:
        raise CompareError('state lacks labels: %s' % missing[:10])
    rows = np.asarray([values[order[int(label)]] for label in target_labels], dtype=float)
    if column is not None:
        return rows[:, column]
    return rows


def _first_positive(text):
    for token in str(text).replace(',', ' ').split():
        try:
            value = float(token)
        except ValueError:
            continue
        if value > 0:
            return value
    return None


def _cable_area_for_instance(contract: dict, deck, instance: str):
    """Resolve the area from this instance's own part section."""
    if instance not in deck.instances:
        return None, 'instance not in deck'
    part = deck.parts[deck.instances[instance]['part']]
    part_elsets = part.get('elsets', {})
    candidates = []
    for section in part.get('sections', []):
        if section.get('type') != 'solid section':
            continue
        elset = section.get('params', {}).get('elset')
        if elset in part_elsets and part_elsets[elset]:
            area = _first_positive((section.get('rows') or [''])[0])
            if area is None:
                return None, 'section %r has no positive area' % elset
            candidates.append((elset, area))
    if not candidates:
        return None, 'no solid section matches this cable part'
    distinct = {float('%.17g' % area) for _, area in candidates}
    if len(distinct) != 1:
        return None, 'multiple section areas in one part: %s' % sorted(distinct)
    return candidates[0][1], 'section elset=%s' % candidates[0][0]


def _energy(metadata: dict, step_name: str = 'Step-SRP',
            region: str = 'Assembly ASSEMBLY'):
    step = metadata.get('steps', {}).get(step_name)
    if step is None:
        return {'step': step_name, 'region': region, 'status': 'missing_step',
                'ALLIE': None, 'ALLSD': None}
    terminal = step.get('energy', {}).get('terminal', {})
    allie = allsd = None
    for key, item in terminal.items():
        if key == '%s__ALLIE' % region:
            allie = float(item['value'])
        if key == '%s__ALLSD' % region:
            allsd = float(item['value'])
    if allie is None or allsd is None:
        return {'step': step_name, 'region': region, 'status': 'missing_region',
                'ALLIE': allie, 'ALLSD': allsd}
    return {'step': step_name, 'region': region, 'status': 'ok',
            'ALLIE': allie, 'ALLSD': allsd}


def response_metrics(state: Path, hold: Path, metadata: Path, geometry: Path,
                     contract: dict, ray, transforms=None, route='v1',
                     reference_area_m2: float = 100.0, deck=None,
                     energy_region: str = 'Assembly ASSEMBLY',
                     audit_dir=None) -> dict:
    step = 'Step-SRP'
    instance = contract['membrane']['instance']
    labels, u = _field(state, step, instance, 'U')
    hlabels, hu = _field(hold, 'Step-GlobalTension', instance, 'U')
    if labels is None or hlabels is None:
        raise CompareError('state/hold lacks membrane U')
    target = sorted(int(label) for label in labels)
    u3 = _join(labels, u, target, column=2)
    h3 = _join(hlabels, hu, target, column=2)
    loaded_minus_hold = u3 - h3
    edge_labels = [int(label) for label in contract['removal']['nodes']]
    edge_u3 = _join(labels, u, edge_labels, column=2) - _join(hlabels, hu, edge_labels, column=2)

    rf_labels, rf = _field(state, step, instance, 'RF')
    rf_resultant = None
    if rf_labels is not None:
        rf_resultant = np.sum(_join(rf_labels, rf, sorted(int(v) for v in rf_labels)), axis=0).tolist()

    anchors = {}
    for target_set, detail in contract['outer_anchors'].items():
        for anchor_instance, label in detail['nodes']:
            alabels, arf = _field(state, step, anchor_instance, 'RF')
            if arf is None:
                anchors['%s/%d' % (anchor_instance, label)] = {'available': False}
                continue
            index = list(int(v) for v in alabels).index(int(label))
            anchors['%s/%d' % (anchor_instance, label)] = {
                'available': True, 'RF_N': arf[index].tolist(),
                'magnitude_N': float(np.linalg.norm(arf[index])),
            }

    cables = {}
    for target_set, detail in contract['outer_anchors'].items():
        for cable_instance, _ in detail['nodes']:
            if deck is None:
                cables[cable_instance] = {'available': False,
                                          'reason': 'deck not supplied for section mapping'}
                continue
            area, area_source = _cable_area_for_instance(contract, deck, cable_instance)
            slabels, s = _element_field(state, step, cable_instance, 'S')
            if s is None or not np.all(np.isfinite(s)) or area is None:
                cables[cable_instance] = {'available': False,
                                          'reason': 'S missing/non-finite or area unresolved',
                                          'area_source': area_source}
                continue
            axial = s[:, 0] * area
            entry = {'available': True, 'area_m2': area, 'area_source': area_source,
                     'min_s11_Pa': float(np.min(s[:, 0])),
                     'max_s11_Pa': float(np.max(s[:, 0])),
                     'min_axial_N': float(np.min(axial)),
                     'max_axial_N': float(np.max(axial)),
                     'strain_policy': 'E11 diagnostic; slack/compression is force-based'}
            elabels, e = _element_field(state, step, cable_instance, 'E')
            if e is not None and np.all(np.isfinite(e)):
                entry['min_e11'] = float(np.min(e[:, 0]))
                entry['max_e11'] = float(np.max(e[:, 0]))
            cables[cable_instance] = entry

    metrics = {
        'state': str(state), 'hold': str(hold),
        'loaded_minus_hold_u3_m': {
            'max_abs': float(np.max(np.abs(loaded_minus_hold))),
            'min': float(np.min(loaded_minus_hold)),
            'max': float(np.max(loaded_minus_hold)),
            'note': 'total pressure-induced deformation; not pure billowing',
        },
        'free_edge_u3_m': {'max_abs': float(np.max(np.abs(edge_u3))),
                           'min': float(np.min(edge_u3)),
                           'max': float(np.max(edge_u3))},
        'membrane_rf_resultant_N': rf_resultant,
        'anchors': anchors,
        'cables': cables,
        'energy': _energy(json.loads(Path(metadata).read_text(encoding='utf-8')),
                          step_name=step, region=energy_region),
        'optical': None,
    }
    if transforms is not None:
        coords = {int(label): tuple(u[index]) for index, label in enumerate(labels)}
        # The state stores U, not COORD.  Rebuild current coordinates from the
        # geometry reference, which is the same reference mesh used by the deck.
        z = np.load(geometry)
        reference = np.asarray(z['node_xyz_m'], dtype=float)
        reference_labels = np.asarray(z['node_labels'], dtype=np.int64)
        reference_order = {int(label): index for index, label in enumerate(reference_labels)}
        for index, label in enumerate(labels):
            coords[int(label)] = tuple(reference[reference_order[int(label)]] + u[index])
        optical = optical_wrench(geometry, coords, ray, transforms, route=route,
                                 audit_dir=audit_dir)
        flat = flat_sail_force(ray, reference_area_m2)
        metrics['optical'] = optical
        metrics['optical']['flat_sail_force_N'] = flat.tolist()
        metrics['optical']['flat_sail_force_magnitude_N'] = float(np.linalg.norm(flat))
        metrics['optical']['useful_relative_to_flat'] = (
            optical['useful_N'] / float(np.linalg.norm(flat))
            if float(np.linalg.norm(flat)) > 0 else None)
    return metrics


def compare(a: dict, b: dict, interpretation: str) -> dict:
    d_u3 = None
    if 'loaded_minus_hold_u3_m' in a and 'loaded_minus_hold_u3_m' in b:
        d_u3 = abs(a['loaded_minus_hold_u3_m']['max_abs']
                   - b['loaded_minus_hold_u3_m']['max_abs'])
    optical = {'a': a.get('optical'), 'b': b.get('optical')}
    if optical['a'] and optical['b']:
        optical['delta_useful_N'] = optical['b']['useful_N'] - optical['a']['useful_N']
        optical['delta_moment_Nm'] = (np.asarray(optical['b']['moment_Nm'])
                                      - np.asarray(optical['a']['moment_Nm'])).tolist()
        optical['delta_moment_magnitude_Nm'] = float(
            np.linalg.norm(np.asarray(optical['delta_moment_Nm'])))
        flat = min(float(optical['a']['flat_sail_force_magnitude_N']),
                   float(optical['b']['flat_sail_force_magnitude_N']))
        optical['relative_useful_delta'] = (
            optical['delta_useful_N'] / flat if flat > 0 else None)
    return {'interpretation': interpretation,
            'delta_loaded_minus_hold_max_abs_m': d_u3,
            'optical_report_only': optical,
            'note': ('between-family differences are controlled support-condition comparisons; '
                     'they are not clamp-only or pure-SRP effects')}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--a-state', required=True, type=Path)
    parser.add_argument('--a-hold', required=True, type=Path)
    parser.add_argument('--b-state', required=True, type=Path)
    parser.add_argument('--b-hold', required=True, type=Path)
    parser.add_argument('--a-metadata', required=True, type=Path)
    parser.add_argument('--b-metadata', required=True, type=Path)
    parser.add_argument('--geometry', required=True, type=Path)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--ray', default='0,0,-1')
    parser.add_argument('--transforms', type=Path)
    parser.add_argument('--reference-area', type=float, default=100.0)
    parser.add_argument('--deck', type=Path,
                        help='derived parent deck for per-instance cable sections')
    parser.add_argument('--audit-dir', type=Path,
                        help='directory with the pinned optical audit modules '
                             '(default: FIXED_ANCHOR_AUDIT_DIR)')
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--interpretation', default='controlled comparison')
    args = parser.parse_args(argv)
    contract = json.loads(args.contract.read_text())
    ray = tuple(float(value) for value in args.ray.split(','))
    transforms = None
    if args.transforms:
        payload = json.loads(args.transforms.read_text())
        transforms = tuple((np.asarray(item['R']), np.asarray(item['t_m']))
                           for item in payload['transforms'])
    deck = sc.parse_deck(args.deck or Path(contract['source']['path']))
    a = response_metrics(args.a_state, args.a_hold, args.a_metadata, args.geometry,
                         contract, ray, transforms=transforms,
                         reference_area_m2=args.reference_area, deck=deck,
                         audit_dir=args.audit_dir)
    b = response_metrics(args.b_state, args.b_hold, args.b_metadata, args.geometry,
                         contract, ray, transforms=transforms,
                         reference_area_m2=args.reference_area, deck=deck,
                         audit_dir=args.audit_dir)
    result = compare(a, b, args.interpretation)
    result['a'] = a
    result['b'] = b
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + '\n',
                        encoding='utf-8', newline='\n')
    print(json.dumps(result, indent=2)[:4000])
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
