"""Portable tests only. All ODB/process objects below are SYNTHETIC MOCKS.
Uses ./code beside this file; SOLARSAIL_CODE_DIR optionally overrides that path.
No Abaqus process, license or actual ODB is used, including the end-to-end test.
"""
import ast
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest.mock import Mock, patch

SCRIPT = Path(__file__).with_name('run_actual_sail_families.py')
spec = importlib.util.spec_from_file_location('workflow', SCRIPT)
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)
CODE = Path(os.environ.get('SOLARSAIL_CODE_DIR', str(SCRIPT.parent/'code'))).resolve()


class SyntheticDoubleValue:
    precision = 'DOUBLE_PRECISION'
    position = 'NODAL'
    def __init__(self, label, instance, data):
        self.nodeLabel, self.instance, self.dataDouble = label, instance, data
    @property
    def data(self):
        raise AssertionError('Double precision must not be read via data')


class WorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = dict(w.DEFAULTS, code_dir=str(CODE), cpus=4)
        cls.g1 = w.source_mesh(cls.c)
        cls.g2 = w.geometry(cls.c)

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='sail-family-test-')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.work = self.root/'work'

    def prepare(self):
        return w.prepare(CODE,self.work)

    def test_real_size_orders_and_geometry(self):
        self.assertEqual(len(self.g1['nodes']),10201)
        self.assertEqual(len(self.g2['nodes']),30501)
        self.assertEqual(len(self.g1['elements']),10100)
        self.assertEqual({e['type'] for e in self.g1['elements']},{'S4','S3'})
        self.assertEqual({e['type'] for e in self.g2['elements']},{'S8R5','STRI65'})
        self.assertEqual([b['start'] for b in self.g2['cables'][-2:]],[[5.,5.,0.],[15.,5.,0.]])

    def test_source_case_hardware(self):
        r = w.check_source_routes(CODE)
        self.assertTrue(r['seed']['cables'])
        self.assertFalse(r['seed']['clamps'])
        self.assertFalse(r['clamp_only']['cables'])
        self.assertTrue(r['clamp_only']['clamp_cable'])
        self.assertEqual(r['seed']['pretension'],'corner2')
        self.assertEqual(r['clamp_only']['live_driver'],'clamp')

    def test_each_config_key_exists_before_apply_globals(self):
        source = (CODE/'run_abaqus_buckle.py').read_text(encoding='utf-8-sig')
        names = set()
        for n in ast.parse(source).body:
            if isinstance(n,ast.Expr) and isinstance(n.value,ast.Call) and isinstance(n.value.func,ast.Attribute) and n.value.func.attr=='apply_globals':
                break
            if isinstance(n,ast.Assign):
                names.update(t.id for t in n.targets if isinstance(t,ast.Name))
            if isinstance(n,ast.ImportFrom):
                names.update(t.asname or t.name for t in n.names)
        for f in w.FAMILIES:
            cfg = w.family_config(self.work,f,self.c)
            self.assertFalse(set(cfg)-names)
            self.assertEqual(cfg['MESH_ORDER'],1)
            self.assertEqual(cfg['THICKNESS'],2.5e-6)
            self.assertFalse(cfg['RELEASE_EDGE_U3'])

    def test_prepare_no_native_or_source_modification(self):
        before = {p:w.sha(CODE/p) for p in w.SOURCE_FILES}
        with patch.object(w.subprocess,'Popen',side_effect=AssertionError('native forbidden')):
            report = self.prepare()
        self.assertEqual(report['native_submissions'],0)
        self.assertEqual(before,{p:w.sha(CODE/p) for p in w.SOURCE_FILES})
        self.assertFalse((self.work/'seed').exists())
        self.assertFalse((self.work/'clamp_only').exists())
        self.assertEqual(w.verify_plan(self.work)['families'],['seed','clamp_only'])

    def test_cli_numeric_arguments_use_actual_family_routes(self):
        self.prepare()
        plan = w.verify_plan(self.work)
        for family, pull in [('seed',0.),('clamp_only',5.56e-6)]:
            command = w.family_command(plan,self.work,family,'abaqus.bat')
            self.assertEqual(command[command.index('--case')+1],family)
            numbers = list(map(float,command[-4:]))
            self.assertEqual(numbers[:2],[.5,.0001])
            self.assertAlmostEqual(numbers[2],pull)
            self.assertEqual(numbers[3],.21)
            self.assertNotIn('paper',command)

    def test_existing_work_is_not_overwritten(self):
        self.prepare()
        with self.assertRaises(FileExistsError):self.prepare()

    def test_native_and_odb_gates_fail_before_access(self):
        with patch.object(w.subprocess,'Popen',side_effect=AssertionError('native forbidden')):
            with self.assertRaises(ValueError):w.run_family(self.work,'seed','missing','none')
        with self.assertRaises(ValueError):w.extract_family(self.work,'seed')

    def test_wrong_approval_prevents_launch(self):
        self.prepare()
        with patch.object(w.subprocess,'Popen',side_effect=AssertionError('native forbidden')):
            with self.assertRaises(ValueError):w.run_family(self.work,'seed',sys.executable,'wrong',True)

    def test_config_tamper_rejected(self):
        self.prepare()
        path = self.work/'seed-config.json'
        cfg = w.read_json(path); cfg['MESH_ORDER']=2; w.write_json(path,cfg)
        with self.assertRaises(ValueError):w.verify_plan(self.work)

    def test_geometry_tamper_rejected(self):
        self.prepare()
        path = self.work/'source-mesh.json'
        g = w.read_json(path); g['nodes'][0][0]=.001; w.write_json(path,g)
        with self.assertRaises(ValueError):w.verify_plan(self.work)

    def test_failed_launcher_retained_and_not_retried(self):
        result = self.prepare()
        with patch.object(w.subprocess,'Popen',return_value=Mock(pid=123,wait=Mock(return_value=7))) as proc:
            with self.assertRaises(RuntimeError):w.run_family(self.work,'seed',sys.executable,result['plan_sha256'],True)
            self.assertEqual(proc.call_count,1)
            with self.assertRaises(FileExistsError):w.run_family(self.work,'seed',sys.executable,result['plan_sha256'],True)
            self.assertEqual(proc.call_count,1)
        self.assertTrue((self.work/'seed'/'failure.json').exists())

    def test_timeout_kills_mock_process_and_preserves_attempt(self):
        result = self.prepare()
        process = Mock(pid=123,wait=Mock(side_effect=[subprocess.TimeoutExpired('mock',1),0]))
        with patch.object(w.subprocess,'Popen',return_value=process), patch.object(w.os,'killpg') as kill, patch.object(w.subprocess,'run') as taskkill:
            with self.assertRaises(subprocess.TimeoutExpired):w.run_family(self.work,'seed',sys.executable,result['plan_sha256'],True,1)
            self.assertEqual(kill.call_count+taskkill.call_count,1)
        self.assertTrue((self.work/'seed'/'attempt.json').exists())

    def test_job_name_matches_original_source_and_fits_limit(self):
        source = (CODE/'run_abaqus_buckle.py').read_text(encoding='utf-8-sig')
        nodes = ast.parse(source).body
        start = next(i for i,n in enumerate(nodes) if isinstance(n,ast.Assign)
                     and any(isinstance(t,ast.Name) and t.id=='ELEM_TAG' for t in n.targets))
        end = next(i for i in range(start,len(nodes)) if isinstance(nodes[i],ast.Expr)
                   and isinstance(nodes[i].value,ast.Call) and isinstance(nodes[i].value.func,ast.Name)
                   and nodes[i].value.func.id=='print')
        # Only the original pure name-building block; never the CAE build/submit entry point.
        fragment = ast.Module(body=nodes[start:end],type_ignores=[])
        for family in w.FAMILIES:
            cfg = w.family_config(self.work,family,self.c)
            env = dict(cfg, x_c=.5, DISP=.0001, CLAMP_DC_EFF=.0556 if family=='clamp_only' else 0.,
                       ELEM_CODE_QUAD='S4', **{n:n for n in ('S4','S4R','S3','M3D4','M3D3')})
            exec(compile(fragment,'original_job_name_only','exec'),env)
            self.assertEqual(w.expected_job_name(family,cfg),env['JOB_NAME'])
            self.assertLessEqual(len(env['JOB_NAME']),80)
        cfg['JOB_SUFFIX']='_actualt25'
        with self.assertRaises(ValueError):w.expected_job_name('clamp_only',cfg)

    def test_eigenvalue_mode_ids_cannot_be_silently_relabelled(self):
        header='MODE NO. EIGENVALUE\n'
        self.assertEqual(w.strict_eigenvalue_ids(header+'1 -1.0D-3\n2 2.5e-3\n'),{1:-.001,2:.0025})
        for rows in ('1 10\n3 30\n','1 10\n1 30\n','2 10\n3 30\n','1 NaN\n'):
            with self.assertRaises(ValueError):w.strict_eigenvalue_ids(header+rows)

    def test_utf8_work_path_extracts_and_combines(self):
        self.work=self.root/'한글 경로'
        self.prepare()
        for family in w.FAMILIES:self.synthetic_family(family)
        text=(self.work/'seed'/'modes.txt').read_text(encoding='utf-8')
        self.assertIn('한글 경로',text)
        result=w.build_analysis(self.work)
        self.assertTrue(Path(result['input']).exists())

    def test_normalization_and_inplane_filter(self):
        self.assertEqual(w.normalize({1:(0.,0.,-2.),2:(0.,0.,1.)},[1,2]),{1:1.,2:-.5})
        self.assertIsNone(w.normalize({1:(1.,0.,1e-8)},[1]))
        with self.assertRaises(ValueError):w.normalize({1:(0.,0.,1.)},[1,2])
        with self.assertRaises(ValueError):w.normalize({1:(0.,0.,float('nan'))},[1])

    def tables(self):
        return {m:{i+1:math.sin(m*.13*p[0]+.21*p[1]) for i,p in enumerate(self.g1['nodes'])} for m in (1,2,3,4)}

    def test_midpoint_transfer_full_coverage_no_renormalization(self):
        tables = self.tables()
        transferred = w.interpolate_tables(self.c,self.g1,self.g2,tables)
        for m in tables:
            self.assertEqual(len(transferred[m]),len(self.g2['nodes']))
            for lab,v in tables[m].items():self.assertEqual(transferred[m][lab],v)
        e = self.g2['elements'][0]['nodes']
        self.assertEqual(transferred[1][e[4]],.5*(tables[1][e[0]]+tables[1][e[1]]))

    def test_transfer_rejects_missing_mode_and_missing_node(self):
        tables = self.tables(); del tables[4]
        with self.assertRaises(ValueError):w.interpolate_tables(self.c,self.g1,self.g2,tables)
        tables = self.tables(); del tables[2][19]
        with self.assertRaises(ValueError):w.interpolate_tables(self.c,self.g1,self.g2,tables)

    def test_transfer_matches_original_interpolator_all_nodes(self):
        # Only configuration imports are supplied; the original algorithm runs unchanged.
        src,out = self.root/'source.txt',self.root/'original.txt'
        tables = self.tables()
        with src.open('w') as f:
            for m,values in tables.items():
                f.write('MODE %d\n'%m)
                for lab,v in values.items():f.write('%d %.17g\n'%(lab,v))
        constants = types.ModuleType('core.constants')
        constants.BASE,constants.HEIGHT,constants.SEED_DIV=20.,10.,200
        with patch.dict(sys.modules,{'core.constants':constants}), patch.object(sys,'path',[str(CODE)]+sys.path):
            original = w.load_module(CODE/'tools/interp_mode_table.py','original_interp_test')
            with patch.object(sys,'argv',['interp','--src',str(src),'--out',str(out)]):original.main()
        _,expected = original.parse(out)
        actual = w.interpolate_tables(self.c,self.g1,self.g2,tables)
        for m in (1,2,3,4):
            self.assertEqual({k:float('%.10e'%v) for k,v in actual[m].items()},expected[m])

    def test_final_deck_is_not_a_buckling_source(self):
        dz = [1e-8*math.sin(p[0]) for p in self.g2['nodes']]
        text = w.analysis_text(self.c,self.g2,dz)
        self.assertNotIn('*Buckle',text)
        self.assertIn('*Step, name=ACT-P, nlgeom=YES',text)
        self.assertIn('*Step, name=ACT-N, nlgeom=YES',text)
        self.assertIn('follower=NO, constant resultant=NO',text)
        self.assertEqual(text.count('*Transform,'),5)
        self.assertLess(text.rfind('*Transform,'),text.index('*End Assembly'))
        self.assertEqual(text.count('*Initial Conditions, type=STRESS'),1)
        self.assertNotIn('SPRING',text.upper())
        for b in self.g2['cables']:
            self.assertIn('CABLE_%s_END, 1, 1, %.16g'%(b['name'].upper(),b['total_stroke_m']),text)
            self.assertAlmostEqual(sum(a*x for a,x in zip(b['axis'],b['global_displacement_m'])),b['total_stroke_m'])
            self.assertAlmostEqual(sum(a*x for a,x in zip(b['local_y'],b['global_displacement_m'])),0.)

    def test_build_requires_both_native_families(self):
        self.prepare()
        with self.assertRaises(FileNotFoundError):w.build_analysis(self.work)
        self.assertFalse((self.work/'analysis').exists())

    def synthetic_family(self,family,frame_ids=(1,2,3,4)):
        # Explicit MOCK fixtures, confined to TemporaryDirectory; never delivered as native evidence.
        d = self.work/family; d.mkdir()
        name = w.read_json(self.work/'plan.json')['expected_job_names'][family]
        for suffix in ('.inp','.odb','.msg'):
            (d/(name+suffix)).write_text('SYNTHETIC UNIT FIXTURE - NOT ABAQUS OUTPUT\n')
        (d/(name+'.sta')).write_text('SYNTHETIC FIXTURE\nTHE ANALYSIS HAS COMPLETED SUCCESSFULLY\n')
        (d/(name+'.dat')).write_text('SYNTHETIC FIXTURE\nMODE NO. EIGENVALUE\n1 -0.001\n2 -0.002\n3 -0.003\n4 -0.004\n')
        r = {'kind':'completed-native-family','family':family,'plan_sha256':w.sha(self.work/'plan.json'),
             'completed':True,'returncode':0,**w.native_artifacts(d)}
        w.write_json(d/'run-receipt.json',r)
        inst = types.SimpleNamespace(name='MEMBRANE-1',nodes=[types.SimpleNamespace(label=i+1,coordinates=p) for i,p in enumerate(self.g1['nodes'])],
            elements=[types.SimpleNamespace(label=e['id'],type=e['type'],connectivity=e['nodes']) for e in self.g1['elements']])
        frames=[types.SimpleNamespace(mode=0)]
        for mode in frame_ids:
            values=[]
            for lab,p in enumerate(self.g1['nodes'],1):
                z=math.sin(.17*mode*p[0]+.23*p[1])
                data=(1.,0.,1e-9) if mode==2 else (0.,0.,z)
                values.append(SyntheticDoubleValue(lab,inst,data))
            def subset(region,position,values=values):
                self.assertIs(region,inst); self.assertEqual(position,'NODAL')
                return types.SimpleNamespace(values=values)
            frames.append(types.SimpleNamespace(mode=mode,description='SYNTHETIC mode %d'%mode,
                         fieldOutputs={'U':types.SimpleNamespace(getSubset=subset)}))
        names=('TOP','RIGHT','LEFT') if family=='seed' else ('CL','CR')
        instances={'MEMBRANE-1':inst,**{'INST_CABLE_'+n:None for n in names}}
        odb=types.SimpleNamespace(rootAssembly=types.SimpleNamespace(instances=instances),steps={'Step-Buckle':types.SimpleNamespace(frames=frames)},close=Mock())
        odb_access=types.ModuleType('odbAccess'); odb_access.openOdb=Mock(return_value=odb)
        constants=types.ModuleType('abaqusConstants'); constants.NODAL='NODAL'; constants.DOUBLE_PRECISION='DOUBLE_PRECISION'
        with patch.dict(sys.modules,{'odbAccess':odb_access,'abaqusConstants':constants}):
            result=w.extract_family(self.work,family,True)
        odb.close.assert_called_once()
        self.assertEqual(result['table_to_native_mode'][2]['native_mode'],3)
        self.assertEqual(result['table_to_native_mode'][1]['eigenvalue'],-.001)
        return result

    def test_all_odb_ids_checked_before_early_mode_selection(self):
        self.prepare()
        with self.assertRaisesRegex(ValueError,'complete .dat table'):
            self.synthetic_family('clamp_only',frame_ids=(1,2,3,99))
        self.assertFalse((self.work/'clamp_only'/'modes.txt').exists())

    def test_synthetic_end_to_end_original_combiner_and_native_adapter(self):
        self.prepare()
        for f in w.FAMILIES:self.synthetic_family(f)
        result=w.build_analysis(self.work)
        self.assertEqual(result['source_modes_per_family'],2)
        self.assertEqual(result['target_nodes'],30501)
        self.assertGreater(result['max_abs_imperfection_m'],0)
        self.assertEqual(result['nonlinear_native_submissions'],0)
        inp=Path(result['input']).read_text()
        self.assertNotIn('*Buckle',inp)
        self.assertIn('TRVEC',inp)
        with self.assertRaises(FileExistsError):w.build_analysis(self.work)

    def test_family_relabel_and_table_tamper_rejected(self):
        self.prepare()
        for f in w.FAMILIES:self.synthetic_family(f)
        mpath=self.work/'seed'/'modes.json'
        m=w.read_json(mpath); m['family']='clamp_only'; w.write_json(mpath,m)
        with self.assertRaises(ValueError):w.build_analysis(self.work)
        m['family']='seed'; w.write_json(mpath,m)
        with (self.work/'seed'/'modes.txt').open('a') as f:f.write('\n99999 1.0\n')
        with self.assertRaises(ValueError):w.build_analysis(self.work)


if __name__=='__main__':
    unittest.main(verbosity=2)