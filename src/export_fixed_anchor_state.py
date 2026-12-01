# -*- coding: utf-8 -*-
"""Abaqus python: export fixed-anchor membrane/cable/anchor state.

Usage:
    abaqus python export_fixed_anchor_state.py ODB OUT.npz OUT.json CONTRACT.json

Unlike the legacy extractor, values are joined by ``value.nodeLabel`` (and
``value.elementLabel``), never by instance-array order.  Missing, duplicate or
foreign labels, a non-NODAL position for nodal fields, or a mixed precision
payload are rejected.  Only the NODAL COORD subset is used as a direct COORD
source; mixed nodal/element-node COORD is never silently flattened.

The extractor writes:
* terminal U/RF/COORD for every requested instance and step;
* terminal cable S/E/EVOL rows with element label + integration point;
* terminal and full-history energy outputs when the ODB exposes them;
* frame series for membrane perimeter and cable-anchor labels;
* availability/precision metadata, including unavailable VF/RP/energy items.

This script is intentionally Python 2/3 compatible because it runs inside the
Abaqus runtime.
"""

from __future__ import print_function

import hashlib
import json
import sys

import numpy as np

try:
    # The Abaqus API requires a SymbolicConstant, not the string 'NODAL'.
    from abaqusConstants import NODAL
except ImportError:  # portable tests must inject a sentinel explicitly
    NODAL = None

INSTANCE_FIELDS_NODAL = ('U', 'RF', 'COORD')
INSTANCE_FIELDS_ELEMENT = ('S', 'E', 'EVOL')
ENERGY_NAMES = ('ALLIE', 'ALLSE', 'ALLSD', 'ALLKE', 'ETOTAL')


def _component_array(value):
    """Return (1-D float array, 'double'|'single')."""
    try:
        data = np.asarray(value.dataDouble, dtype=np.float64)
        precision = 'double'
    except Exception:
        data = np.asarray(value.data, dtype=np.float64)
        precision = 'single'
    if data.ndim == 0:
        data = data.reshape(1)
    return data.reshape(-1), precision


def _label(value, attribute):
    label = getattr(value, attribute, None)
    if label is None:
        raise RuntimeError('%s is None; refusing order-based fallback' % attribute)
    return int(label)


def _position(value):
    position = getattr(value, 'position', None)
    if position is None:
        return None
    return str(position).upper()


def extract_nodal(field_output, expected_labels, field, instance_name,
                  require_position=True, position=None):
    """Join NODAL values by nodeLabel into sorted-label order.

    ``position`` defaults to the imported Abaqus ``NODAL`` SymbolicConstant.
    A portable test must inject that sentinel; the function refuses to send a
    string because the vendor API does not accept one.
    """
    if position is None:
        position = NODAL
    if position is None:
        raise RuntimeError('NODAL SymbolicConstant is unavailable; refusing string position')
    subset = field_output.getSubset(region=expected_labels['region'], position=position)
    expected = set(int(label) for label in expected_labels['labels'])
    rows = {}
    precisions = set()
    positions = set()
    for value in subset.values:
        position = _position(value)
        positions.add(position)
        if require_position and position != 'NODAL':
            raise RuntimeError('%s/%s returned non-NODAL position %r'
                               % (instance_name, field, position))
        label = _label(value, 'nodeLabel')
        if label not in expected:
            raise RuntimeError('%s/%s returned foreign node label %d'
                               % (instance_name, field, label))
        if label in rows:
            raise RuntimeError('%s/%s returned duplicate node label %d'
                               % (instance_name, field, label))
        data, precision = _component_array(value)
        rows[label] = data
        precisions.add(precision)
    missing = sorted(expected - set(rows))
    if missing:
        raise RuntimeError('%s/%s is missing %d node labels: %s'
                           % (instance_name, field, len(missing), missing[:20]))
    if len(precisions) > 1:
        raise RuntimeError('%s/%s mixes single and double precision: %s'
                           % (instance_name, field, sorted(precisions)))
    labels = sorted(expected)
    widths = set(len(rows[label]) for label in labels)
    if len(widths) != 1:
        raise RuntimeError('%s/%s has inconsistent component counts %s'
                           % (instance_name, field, sorted(widths)))
    array = np.asarray([rows[label] for label in labels], dtype=np.float64)
    return labels, array, {'precision': sorted(precisions), 'positions': sorted(positions),
                           'count': len(labels), 'components': array.shape[1] if array.ndim > 1 else 0}


def extract_element(field_output, expected_elements, field, instance_name,
                    region):
    """Collect element values with elementLabel + integration point."""
    subset = field_output.getSubset(region=region)
    expected = set(int(label) for label in expected_elements)
    labels = []
    points = []
    rows = []
    precisions = set()
    positions = set()
    for value in subset.values:
        positions.add(_position(value))
        label = _label(value, 'elementLabel')
        if label not in expected:
            raise RuntimeError('%s/%s returned foreign element label %d'
                               % (instance_name, field, label))
        point = getattr(value, 'integrationPoint', None)
        data, precision = _component_array(value)
        labels.append(label)
        points.append(-1 if point is None else int(point))
        rows.append(data)
        precisions.add(precision)
    if not labels:
        raise RuntimeError('%s/%s returned no element values' % (instance_name, field))
    if len(precisions) > 1:
        raise RuntimeError('%s/%s mixes single and double precision' % (instance_name, field))
    widths = set(len(row) for row in rows)
    if len(widths) != 1:
        raise RuntimeError('%s/%s has inconsistent component counts' % (instance_name, field))
    return (np.asarray(labels, dtype=np.int64), np.asarray(points, dtype=np.int64),
            np.asarray(rows, dtype=np.float64),
            {'precision': sorted(precisions), 'positions': sorted(positions),
             'values': len(labels), 'components': len(rows[0])})


def _history_energy(step):
    """Return energy history series and terminal values if present."""
    series = {}
    terminal = {}
    for region_name, region in step.historyRegions.items():
        outputs = getattr(region, 'historyOutputs', None)
        if outputs is None:
            continue
        for name in ENERGY_NAMES:
            if name not in outputs:
                continue
            output = outputs[name]
            data = list(output.data)
            times = []
            values = []
            for item in data:
                times.append(float(item[0]))
                values.append(float(item[1]))
            if not times:
                continue
            key = '%s__%s' % (region_name, name)
            series[key] = {'time': times, 'value': values}
            terminal[key] = {'time': times[-1], 'value': values[-1]}
    return series, terminal


def _series_from_frames(step, field, expected_labels, full_labels, region, instance_name):
    """Label-join the full instance, then select the requested labels.

    Passing only a label subset to an instance-wide ``getSubset`` would make
    every other instance node "foreign" and silently drop all frames.
    """
    expected = sorted(int(value) for value in expected_labels)
    full = sorted(int(value) for value in full_labels)
    if not set(expected) <= set(full):
        return None, None, {'status': 'missing_labels',
                            'missing': sorted(set(expected) - set(full))[:20],
                            'frames': len(step.frames)}
    frames = []
    rows = []
    errors = []
    for frame in step.frames:
        if field not in frame.fieldOutputs:
            errors.append('frame %.6g lacks %s' % (float(frame.frameValue), field))
            continue
        try:
            label_order, array, field_meta = extract_nodal(
                frame.fieldOutputs[field], {'region': region, 'labels': full},
                field, instance_name)
        except RuntimeError as exc:
            errors.append(str(exc))
            continue
        order = {int(label): index for index, label in enumerate(label_order)}
        if any(label not in order for label in expected):
            errors.append('requested labels missing in frame %.6g' % float(frame.frameValue))
            continue
        frames.append(float(frame.frameValue))
        rows.append(np.asarray([array[order[label]] for label in expected], dtype=np.float64))
    if not rows:
        return None, None, {'status': 'unavailable', 'frames': len(step.frames),
                            'errors': errors[:5]}
    return (np.asarray(frames, dtype=np.float64), np.asarray(rows, dtype=np.float64),
            {'status': 'ok', 'frames': len(frames), 'errors': errors[:5],
             'labels': expected})


def _instance_region(odb, instance_name):
    if instance_name not in odb.rootAssembly.instances:
        raise RuntimeError('ODB lacks instance %r' % instance_name)
    return odb.rootAssembly.instances[instance_name]


def _instance_labels(instance):
    labels = sorted(int(node.label) for node in instance.nodes)
    if len(labels) != len(set(labels)):
        raise RuntimeError('instance %r has duplicate node labels' % instance.name)
    return labels


def _instance_element_labels(instance):
    elements = getattr(instance, 'elements', None)
    if elements is None:
        return []
    labels = sorted(int(element.label) for element in elements)
    if len(labels) != len(set(labels)):
        raise RuntimeError('instance %r has duplicate element labels' % instance.name)
    return labels


def _labels_digest(labels):
    array = np.asarray(labels, dtype=np.int64)
    try:
        raw = array.tobytes()
    except AttributeError:
        raw = array.tostring()
    return hashlib.sha256(raw).hexdigest()


def _set_region(odb, set_name):
    sets = odb.rootAssembly.nodeSets
    for candidate in (set_name, set_name.upper(), set_name.lower()):
        if candidate in sets:
            return sets[candidate]
    return None


def _extract_rp_sets(step, odb, contract):
    payload = {}
    meta = {}
    refs = contract.get('constraints', {}).get('coupling_refs', {})
    for name, detail in refs.items():
        set_name = detail.get('ref_node')
        if not set_name:
            continue
        region = _set_region(odb, set_name)
        if region is None:
            meta[name] = {'available': False, 'reason': 'node set %r not in ODB' % set_name}
            continue
        labels = []
        for node in region.nodes:
            labels.append(int(node.label))
        if not labels:
            meta[name] = {'available': False, 'reason': 'node set %r is empty' % set_name}
            continue
        entry = {'available': True, 'set': set_name, 'labels': labels, 'fields': {}}
        for field in ('U', 'RF'):
            if field not in step.frames[-1].fieldOutputs:
                entry['fields'][field] = {'available': False}
                continue
            try:
                order, array, field_meta = extract_nodal(
                    step.frames[-1].fieldOutputs[field],
                    {'region': region, 'labels': labels}, field, name)
                payload['terminal__%s__RP__%s__%s' % (step.name, name, field)] = array
                payload['terminal__%s__RP__%s__labels' % (step.name, name)] = np.asarray(order)
                entry['fields'][field] = {'available': True, 'meta': field_meta}
            except RuntimeError as exc:
                entry['fields'][field] = {'available': False, 'reason': str(exc)}
        meta[name] = entry
    return payload, meta


def extract_step(step, odb, contract, case_config):
    payload = {}
    meta = {'frames': len(step.frames), 'fields': {}, 'series': {}, 'energy': {}}
    if not step.frames:
        raise RuntimeError('step %r has no frames' % step.name)
    frame = step.frames[-1]
    meta['terminal_increment'] = int(frame.incrementNumber)
    meta['terminal_frame_value'] = float(frame.frameValue)

    membrane_instance = contract['membrane']['instance']
    instance_names = [membrane_instance]
    for target, detail in contract.get('outer_anchors', {}).items():
        for instance, _ in detail['nodes']:
            if instance not in instance_names:
                instance_names.append(instance)
    for target, detail in contract.get('constraints', {}).get('coupling_refs', {}).items():
        for instance, _ in detail.get('nodes', []):
            if instance == 'ASSEMBLY':
                continue
            if instance not in instance_names:
                instance_names.append(instance)

    for instance_name in instance_names:
        region = _instance_region(odb, instance_name)
        labels = _instance_labels(region)
        entry = {'node_count': len(labels), 'labels_sha256': _labels_digest(labels),
                 'fields': {}}
        payload['labels__%s' % instance_name] = np.asarray(labels, dtype=np.int64)
        expected_elements = _instance_element_labels(region)
        entry['element_count'] = len(expected_elements)
        for field in INSTANCE_FIELDS_NODAL:
            if field not in frame.fieldOutputs:
                entry['fields'][field] = {'available': False, 'reason': 'field absent'}
                continue
            try:
                order, array, field_meta = extract_nodal(
                    frame.fieldOutputs[field], {'region': region, 'labels': labels},
                    field, instance_name)
                payload['terminal__%s__%s__%s' % (step.name, instance_name, field)] = array
                entry['fields'][field] = {'available': True, 'meta': field_meta}
            except RuntimeError as exc:
                entry['fields'][field] = {'available': False, 'reason': str(exc)}
        for field in INSTANCE_FIELDS_ELEMENT:
            if field not in frame.fieldOutputs:
                entry['fields'][field] = {'available': False, 'reason': 'field absent'}
                continue
            try:
                element_labels, points, rows, field_meta = extract_element(
                    frame.fieldOutputs[field], expected_elements,
                    field, instance_name, region)
                key = 'terminal__%s__%s__%s' % (step.name, instance_name, field)
                payload[key + '__values'] = rows
                payload[key + '__element_labels'] = element_labels
                payload[key + '__integration_points'] = points
                entry['fields'][field] = {'available': True, 'meta': field_meta}
            except RuntimeError as exc:
                entry['fields'][field] = {'available': False, 'reason': str(exc)}
        # VF is optional and may be absent from the deck's output requests.
        if 'VF' in frame.fieldOutputs:
            try:
                order, array, field_meta = extract_nodal(
                    frame.fieldOutputs['VF'], {'region': region, 'labels': labels},
                    'VF', instance_name)
                payload['terminal__%s__%s__VF' % (step.name, instance_name)] = array
                entry['fields']['VF'] = {'available': True, 'meta': field_meta}
            except RuntimeError as exc:
                entry['fields']['VF'] = {'available': False, 'reason': str(exc)}
        else:
            entry['fields']['VF'] = {'available': False, 'reason': 'field absent'}
        meta['fields'][instance_name] = entry

    # Frame series for membrane perimeter and outer anchors.
    membrane_region = _instance_region(odb, membrane_instance)
    membrane_labels = _instance_labels(membrane_region)
    edge_labels = sorted(int(label) for label in contract['removal']['nodes'])
    for field in ('U', 'RF'):
        times, series, series_meta = _series_from_frames(
            step, field, edge_labels, membrane_labels, membrane_region, membrane_instance)
        meta['series']['edge__%s' % field] = series_meta
        if times is not None:
            payload['series__%s__edge__%s__frames' % (step.name, field)] = times
            payload['series__%s__edge__%s__values' % (step.name, field)] = series
    for target, detail in contract.get('outer_anchors', {}).items():
        for instance, label in detail['nodes']:
            region = _instance_region(odb, instance)
            instance_labels = _instance_labels(region)
            for field in ('U', 'RF'):
                times, series, series_meta = _series_from_frames(
                    step, field, [label], instance_labels, region, instance)
                key = 'series__%s__anchor__%s__%d__%s' % (step.name, instance, label, field)
                meta['series']['anchor__%s__%d__%s' % (instance, label, field)] = series_meta
                if times is not None:
                    payload[key + '__frames'] = times
                    payload[key + '__values'] = series
    rp_payload, rp_meta = _extract_rp_sets(step, odb, contract)
    payload.update(rp_payload)
    meta['rp_sets'] = rp_meta

    energy_series, energy_terminal = _history_energy(step)
    for key, item in energy_series.items():
        safe = key.replace(' ', '_').replace('/', '_')
        payload['energy__%s__%s__time' % (step.name, safe)] = np.asarray(item['time'])
        payload['energy__%s__%s__value' % (step.name, safe)] = np.asarray(item['value'])
    meta['energy']['series'] = energy_series
    meta['energy']['terminal'] = energy_terminal
    return payload, meta


def main(argv=None):
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 4:
        raise SystemExit('usage: export_fixed_anchor_state.py ODB OUT.npz OUT.json CONTRACT.json')
    odb_path, npz_path, json_path, contract_path = args
    with open(contract_path) as handle:
        contract = json.load(handle)
    if contract.get('support_model') != 'fixed_anchor_cable_supported_v1':
        raise RuntimeError('contract is not for fixed_anchor_cable_supported_v1')
    case_config = contract.get('inputs', {})
    from odbAccess import openOdb

    odb = openOdb(odb_path, readOnly=True)
    try:
        payload = {}
        metadata = {
            'schema': 'fixed-anchor-state-export/v1',
            'odb': odb_path,
            'contract_sha256': contract.get('contract_sha256'),
            'contract_path': contract_path,
            'support_model': contract.get('support_model'),
            'membrane_instance': contract['membrane']['instance'],
            'steps': {},
            'unavailable': [],
        }
        for step_name in odb.steps.keys():
            step = odb.steps[step_name]
            step_payload, step_meta = extract_step(step, odb, contract, case_config)
            payload.update(step_payload)
            metadata['steps'][step_name] = step_meta
        np.savez_compressed(npz_path, **payload)
        with open(json_path, 'w') as handle:
            json.dump(metadata, handle, indent=2, sort_keys=True)
        print('wrote', npz_path, 'arrays', len(payload), 'steps', list(metadata['steps']))
    finally:
        odb.close()


if __name__ == '__main__':
    main()
