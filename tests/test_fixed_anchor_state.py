import numpy as np
import pytest

import export_fixed_anchor_state as exporter


class FakeValue(object):
    def __init__(self, node_label=None, element_label=None, position='NODAL',
                 data=None, data_double=None, integration_point=None):
        self.nodeLabel = node_label
        self.elementLabel = element_label
        self.position = position
        self._data = data
        self._data_double = data_double
        self.integrationPoint = integration_point

    @property
    def data(self):
        return self._data

    @property
    def dataDouble(self):
        if self._data_double is None:
            raise AttributeError('no dataDouble')
        return self._data_double


class FakeSubset(object):
    def __init__(self, values):
        self.values = values


class FakeField(object):
    def __init__(self, values):
        self.values = values

    def getSubset(self, region=None, position=None):
        if position is not None and position is not exporter.NODAL:
            raise AssertionError('expected the injected NODAL sentinel, got %r' % (position,))
        return FakeSubset(self.values)


@pytest.fixture(autouse=True)
def nodal_sentinel(monkeypatch):
    sentinel = object()
    monkeypatch.setattr(exporter, 'NODAL', sentinel)
    return sentinel


REGION = object()
EXPECTED = {'region': REGION, 'labels': [1, 2, 3]}


def test_missing_nodal_constant_is_rejected(monkeypatch):
    monkeypatch.setattr(exporter, 'NODAL', None)
    with pytest.raises(RuntimeError, match='NODAL SymbolicConstant'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=1, data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')


def test_label_join_is_order_independent():
    field = FakeField([
        FakeValue(node_label=3, data_double=(3.0, 0.0, 0.0)),
        FakeValue(node_label=1, data_double=(1.0, 0.0, 0.0)),
        FakeValue(node_label=2, data_double=(2.0, 0.0, 0.0)),
    ])
    labels, array, meta = exporter.extract_nodal(field, EXPECTED, 'U', 'MEMBRANE-1')
    assert labels == [1, 2, 3]
    assert np.array_equal(array[:, 0], [1.0, 2.0, 3.0])
    assert meta['precision'] == ['double']


def test_missing_duplicate_foreign_and_non_nodal_are_rejected():
    with pytest.raises(RuntimeError, match='missing'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=1, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=3, data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')
    with pytest.raises(RuntimeError, match='duplicate'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=1, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=1, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=2, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=3, data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')
    with pytest.raises(RuntimeError, match='foreign'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=1, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=2, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=4, data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')
    with pytest.raises(RuntimeError, match='non-NODAL'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=1, position='ELEMENT_NODAL', data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')


def test_none_label_and_mixed_precision_are_rejected():
    with pytest.raises(RuntimeError, match='nodeLabel is None'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=None, data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')
    with pytest.raises(RuntimeError, match='mixes single and double'):
        exporter.extract_nodal(FakeField([
            FakeValue(node_label=1, data_double=(0.0, 0.0, 0.0)),
            FakeValue(node_label=2, data=(0.0, 0.0, 0.0)),
            FakeValue(node_label=3, data_double=(0.0, 0.0, 0.0)),
        ]), EXPECTED, 'U', 'MEMBRANE-1')


def test_single_precision_is_preserved_in_metadata():
    field = FakeField([
        FakeValue(node_label=1, data=(1.0, 2.0, 3.0)),
        FakeValue(node_label=2, data=(4.0, 5.0, 6.0)),
        FakeValue(node_label=3, data=(7.0, 8.0, 9.0)),
    ])
    labels, array, meta = exporter.extract_nodal(field, EXPECTED, 'U', 'MEMBRANE-1')
    assert meta['precision'] == ['single']
    assert array.shape == (3, 3)


def test_element_join_uses_element_label_and_point():
    field = FakeField([
        FakeValue(element_label=2, position='INTEGRATION_POINT', integration_point=1,
                  data_double=(2.0, 0.0, 0.0)),
        FakeValue(element_label=1, position='INTEGRATION_POINT', integration_point=1,
                  data_double=(1.0, 0.0, 0.0)),
    ])
    labels, points, rows, meta = exporter.extract_element(field, [1, 2], 'S', 'Inst_Cable', REGION)
    assert labels.tolist() == [2, 1]
    assert points.tolist() == [1, 1]
    assert rows[:, 0].tolist() == [2.0, 1.0]
    assert meta['values'] == 2


def test_element_foreign_label_is_rejected():
    field = FakeField([
        FakeValue(element_label=9, position='INTEGRATION_POINT', integration_point=1,
                  data_double=(1.0,)),
    ])
    with pytest.raises(RuntimeError, match='foreign element label'):
        exporter.extract_element(field, [1, 2], 'S', 'Inst_Cable', REGION)


class FakeRegion(object):
    def __init__(self, outputs):
        self.historyOutputs = outputs


class FakeStep(object):
    def __init__(self, regions):
        self.historyRegions = regions


def test_energy_history_terminal_values():
    step = FakeStep({
        'Assembly ASSEMBLY': FakeRegion({
            'ALLIE': type('Output', (), {'data': [(0.0, 1.0), (1.0, 2.0)]})(),
            'ALLSD': type('Output', (), {'data': [(0.0, 0.1), (1.0, 0.2)]})(),
        })
    })
    series, terminal = exporter._history_energy(step)
    assert series['Assembly ASSEMBLY__ALLIE']['value'] == [1.0, 2.0]
    assert terminal['Assembly ASSEMBLY__ALLSD']['value'] == 0.2


class FakeNode(object):
    def __init__(self, label):
        self.label = label


class FakeElement(object):
    def __init__(self, label):
        self.label = label


class FakeInstance(object):
    def __init__(self, name, node_labels, element_labels):
        self.name = name
        self.nodes = [FakeNode(label) for label in node_labels]
        self.elements = [FakeElement(label) for label in element_labels]


class RegionField(object):
    """Strict instance-region field used by the extract_step integration test."""

    def __init__(self, values_by_region):
        self.values_by_region = values_by_region

    def getSubset(self, region=None, position=None):
        if position is not None and position is not exporter.NODAL:
            raise AssertionError('expected the injected NODAL sentinel, got %r' % (position,))
        return FakeSubset(self.values_by_region[region])


class FakeFrame(object):
    def __init__(self, fields, value=1.0, increment=1):
        self.fieldOutputs = fields
        self.frameValue = value
        self.incrementNumber = increment


class FakeStepObject(object):
    def __init__(self, name, frames, history=None):
        self.name = name
        self.frames = frames
        self.historyRegions = history or {}


class FakeAssemblyObject(object):
    def __init__(self, instances):
        self.instances = instances
        self.nodeSets = {}


class FakeOdb(object):
    def __init__(self, instances, steps):
        self.rootAssembly = FakeAssemblyObject(instances)
        self.steps = steps


def _nodal_values(labels, offset=0.0):
    return [FakeValue(node_label=label, data_double=(float(label) + offset, 0.0, 0.0))
            for label in labels]


def _element_values(label=1, value=1.0):
    return [FakeValue(element_label=label, position='INTEGRATION_POINT',
                      integration_point=1, data_double=(value, 0.0, 0.0, 0.0, 0.0, 0.0))]


def test_extract_step_integrates_membrane_and_cable_series():
    membrane = FakeInstance('MEMBRANE-1', list(range(1, 9)), [1])
    cable = FakeInstance('Inst_Cable_Top', [1, 2], [1])
    fields = {
        'U': RegionField({membrane: _nodal_values(range(1, 9)),
                          cable: _nodal_values([1, 2], 10.0)}),
        'RF': RegionField({membrane: _nodal_values(range(1, 9), 20.0),
                           cable: _nodal_values([1, 2], 30.0)}),
        'COORD': RegionField({membrane: _nodal_values(range(1, 9), 40.0),
                              cable: _nodal_values([1, 2], 50.0)}),
        'S': RegionField({membrane: _element_values(1, 1e6),
                          cable: _element_values(1, 2e6)}),
        'E': RegionField({membrane: _element_values(1, 1e-3),
                          cable: _element_values(1, 2e-3)}),
        'EVOL': RegionField({membrane: _element_values(1, 1.0),
                             cable: _element_values(1, 1.0)}),
    }
    frame = FakeFrame(fields)
    step = FakeStepObject('Step-SRP', [frame])
    odb = FakeOdb({'MEMBRANE-1': membrane, 'Inst_Cable_Top': cable},
                  {'Step-SRP': step})
    contract = {
        'membrane': {'instance': 'MEMBRANE-1'},
        'removal': {'nodes': list(range(1, 9))},
        'outer_anchors': {'CABLE_TOP_ENDSET': {'nodes': [['Inst_Cable_Top', 2]]}},
        'constraints': {'coupling_refs': {}},
    }
    payload, meta = exporter.extract_step(step, odb, contract, {})
    assert payload['terminal__Step-SRP__MEMBRANE-1__U'].shape == (8, 3)
    assert payload['terminal__Step-SRP__Inst_Cable_Top__RF'].shape == (2, 3)
    assert payload['terminal__Step-SRP__Inst_Cable_Top__S__values'].shape == (1, 6)
    assert payload['series__Step-SRP__edge__U__values'].shape == (1, 8, 3)
    assert payload['series__Step-SRP__anchor__Inst_Cable_Top__2__U__values'].shape == (1, 1, 3)
    assert meta['series']['anchor__Inst_Cable_Top__2__U']['status'] == 'ok'


class FakeNodeSet(object):
    def __init__(self, labels):
        self.nodes = [FakeNode(label) for label in labels]


def test_rp_assembly_node_set_extraction():
    rp = FakeNodeSet([1])
    fields = {
        'U': RegionField({rp: [FakeValue(node_label=1, data_double=(0.1, 0.2, 0.3))]}),
        'RF': RegionField({rp: [FakeValue(node_label=1, data_double=(1.0, 2.0, 3.0))]}),
    }
    frame = FakeFrame(fields)
    step = FakeStepObject('Step-SRP', [frame])
    odb = FakeOdb({}, {'Step-SRP': step})
    odb.rootAssembly.nodeSets = {'TOP_RP_SET': rp}
    contract = {'constraints': {'coupling_refs': {
        'Top': {'ref_node': 'TOP_RP_SET', 'nodes': []}}}}
    payload, meta = exporter._extract_rp_sets(step, odb, contract)
    assert payload['terminal__Step-SRP__RP__Top__U'].shape == (1, 3)
    assert payload['terminal__Step-SRP__RP__Top__RF'].shape == (1, 3)
    assert meta['Top']['available'] is True
    assert meta['Top']['fields']['U']['available'] is True
