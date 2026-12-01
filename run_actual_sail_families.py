#!/usr/bin/env python3
"""Actual sail: two FIRST-ORDER source families -> 2+2 modes -> nonlinear sail.

Run this file from an existing SolarSail-MFBO checkout; no ZIP/vendor package.
Requires Python >=3.10. Ordinary preparation/build do not import Abaqus.

  python run_actual_sail_families.py prepare --code-dir ./code --work ./actual-sail
  python run_actual_sail_families.py run-family --work ./actual-sail --family seed
    --abaqus <abaqus.bat> --approve-native --approved-plan <plan sha256>
  ... run-family --family clamp_only (separate explicit native authorization)
  abaqus python run_actual_sail_families.py extract-family --work ./actual-sail
    --family seed --allow-odb-read
  ... extract-family --family clamp_only --allow-odb-read
  python run_actual_sail_families.py build-analysis --work ./actual-sail

The last command writes analysis/actual_sail.inp; it DOES NOT submit it.
Mode jobs call the repository's UNMODIFIED run_abaqus_buckle.py with explicit
--case seed / --case clamp_only, MESH_ORDER=1 and separate fresh run directories.
Current make_seed.py may select cable-free 'paper'; that is NOT this user's recipe.
The nonlinear model alone uses S8R5/STRI65, five cables, axis-aligned end strokes,
and global -Z current-area TRVEC. Mid-edge interpolation is the existing
code/tools/interp_mode_table.py arithmetic, without re-normalization/smoothing.
Source families retain their original edge constraints; the final physical
five-cable model has no added edge pins or springs. Source preload is NOT equated
to the final sigma*L/E actuator displacement. No convergence/physical equivalence
is claimed by portable tests. No source edits, solver retries, Git operations,
optimizer, degradation/recovery stages or automatic nonlinear submission.
"""
from __future__ import annotations
import argparse
import ast
import contextlib
import hashlib
import importlib.util
import io
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

NAMES = ('Top', 'Right', 'Left', 'CL', 'CR')
FAMILIES = ('seed', 'clamp_only')
SCHEMA = 'actual-sail-family-workflow/v2'
SOURCE_FILES = ('run_abaqus_buckle.py', 'aba_grid_mesh.py', 'analysis_config.py',
                'core/constants.py', 'aba_mode_from_odb.py', 'aba_imperfection.py',
                'combine_mode_tables.py', 'coalescence_check.py',
                'buckle_mode_report.py', 'eval_abaqus.py', 'tools/interp_mode_table.py')
# Explicit target-only settings. Buckling source settings are in family_config().
DEFAULTS = {'base_m': 20.0, 'height_m': 10.0, 'thickness_m': 2.5e-06, 'seed_div': 200, 'reference_cable_stress_Pa': 17100000.0, 'clamp_stress_ratio': 1.0, 'membrane_initial_stress_Pa': 500.0, 'stabilize': 0.0002, 'initial_increment': 0.001, 'minimum_increment': 1e-08, 'maximum_increment': 0.005, 'traction_Pa': 8.78372736e-06, 'traction_direction_global': [0.0, 0.0, -1.0], 'imperfection_amplitude_t': 0.1}

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()

def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False,
                                    separators=(',', ':')).encode()).hexdigest()

def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))

def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n',
                          encoding='utf-8')

def positive(value, name, allow_zero=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(name + ' must be numeric')
    if not math.isfinite(value) or value < 0 or (not allow_zero and value == 0):
        raise ValueError(name + ' is outside its valid range')
    return float(value)

def exclusive_dir(path):
    path=Path(path)
    if path.exists():
        raise FileExistsError('Use a fresh output directory: '+str(path))
    path.mkdir(parents=True)
    return path

def rows(values, count=12):
    return [', '.join(str(v) for v in values[i:i+count]) for i in range(0,len(values),count)]

def vec(v):
    return ', '.join('%.16g' % x for x in v)

def geometry(c):
    grid = grid_module(c)
    nodes, quads, tris = grid.generate_grid(c['base_m'], c['height_m'], c['seed_div'])
    nodes, quads, tris = grid._second_order(nodes, quads, tris)
    coords = [[float(x), float(y), 0.] for x, y in nodes]
    elements = []
    for typ, conn in (('S8R5', quads), ('STRI65', tris)):
        for row in conn:
            elements.append({'id': len(elements)+1, 'type': typ,
                             'nodes': [i+1 for i in row]})
    a = math.radians(28.6)
    starts = [(10.,10.,0.), (20.,0.,0.), (0.,0.,0.), (5.,5.,0.), (15.,5.,0.)]
    axes = [(0.,1.,0.), (math.cos(a),-math.sin(a),0.),
            (-math.cos(a),-math.sin(a),0.),
            (-math.sqrt(.5),math.sqrt(.5),0.), (math.sqrt(.5),math.sqrt(.5),0.)]
    cables = []
    for name, start, direction, length in zip(NAMES, starts, axes, (.280,.689,.689,.5,.5)):
        radius = .21 if name in ('CL','CR') else .2
        patch = [i+1 for i, p in enumerate(coords)
                 if math.hypot(p[0]-start[0], p[1]-start[1]) <= radius+1e-12]
        if len(patch) < 3:
            raise ValueError('Patch too coarse: ' + name)
        # A distributing cloud must span an area, not just one line.
        pts = [coords[i-1] for i in patch]
        if not any(abs((p[0]-pts[0][0])*(r[1]-pts[0][1])-(p[1]-pts[0][1])*(r[0]-pts[0][0])) > 1e-12
                   for p in pts[1:] for r in pts[1:]):
            raise ValueError('Collinear coupling patch: ' + name)
        stress = c['reference_cable_stress_Pa'] * (c['clamp_stress_ratio'] if name in ('CL','CR') else 1.)
        stroke = stress*length/62e9
        cables.append({'name':name, 'start':list(start),
                       'end':[start[i]+length*direction[i] for i in range(3)],
                       'axis':list(direction), 'local_y':[-direction[1],direction[0],0.],
                       'length_m':length, 'patch_radius_m':radius, 'patch_nodes':patch,
                       'reference_stress_Pa':stress, 'total_stroke_m':stroke,
                       'global_displacement_m':[stroke*v for v in direction]})
    clouds = [set(item['patch_nodes']) for item in cables]
    if any(clouds[i] & clouds[j] for i in range(5) for j in range(i)):
        raise ValueError('Coupling clouds overlap')
    for left, right in ((2,1),(3,4)):
        reflected = {(round(20-coords[i-1][0],9),round(coords[i-1][1],9)) for i in clouds[left]}
        target = {(round(coords[i-1][0],9),round(coords[i-1][1],9)) for i in clouds[right]}
        if reflected != target:
            raise ValueError('Asymmetric coupling membership')
    return {'nodes':coords, 'elements':elements, 'cables':cables}

def model_lines(c, g, dz=None):
    dz = dz if dz is not None else [0.]*len(g['nodes'])
    if len(dz) != len(g['nodes']) or not all(math.isfinite(v) for v in dz):
        raise ValueError('Invalid imperfection coverage')
    s = ['*Heading', '** Fivepoint displacement-driven sail; no native qualification implied',
         '*Preprint, echo=NO, model=YES, history=YES, contact=NO', '*Part, name=MEMBRANE', '*Node']
    for i, p in enumerate(g['nodes']):
        s.append('%d, %s' % (i+1,vec([p[0],p[1],p[2]+dz[i]])))
    for typ in ('S8R5','STRI65'):
        s.append('*Element, type='+typ)
        s.extend('%d, %s' % (el['id'],', '.join(map(str,el['nodes']))) for el in g['elements'] if el['type']==typ)
    s += ['*Elset, elset=All_Elem, generate', '1, %d, 1' % len(g['elements']),
          '*Nset, nset=All, generate','1, %d, 1' % len(g['nodes']),
          '*Shell Section, elset=All_Elem, material=Kapton', '%.16g, 5' % c['thickness_m'], '*End Part']
    for cab in g['cables']:
        name=cab['name']
        s += ['*Part, name=Cable_'+name, '*Node', '1, '+vec(cab['start']),
              '2, '+vec(cab['end']), '*Element, type=T3D2','1, 1, 2',
              '*Elset, elset=All_Elem','1,','*Solid Section, elset=All_Elem, material=Kevlar',
              '%.16g,' % (math.pi*(5e-4)**2), '*End Part']
    s += ['*Assembly, name=Assembly','*Instance, name=MEMBRANE-1, part=MEMBRANE','*End Instance']
    for cab in g['cables']:
        name=cab['name']
        s += ['*Instance, name=Inst_Cable_%s, part=Cable_%s' % (name,name),'*End Instance']
    s += ['*Node'] + ['%d, %s' % (i+1,vec(cab['start'])) for i,cab in enumerate(g['cables'])]
    for i,cab in enumerate(g['cables']):
        name=cab['name'];stem='CABLE_'+name.upper()
        s += ['*Nset, nset=%s_START, instance=Inst_Cable_%s' % (stem,name),'1,',
              '*Nset, nset=%s_END, instance=Inst_Cable_%s' % (stem,name),'2,',
              '*Nset, nset=%s_RP' % name,'%d,' % (i+1),
              '*Nset, nset=%s_PATCH, instance=MEMBRANE-1' % name] + rows(cab['patch_nodes'])
        s += ['*Surface, type=NODE, name=%s_PATCH_SURF' % name,name+'_PATCH, 1.',
              '*Surface, type=NODE, name=%s_RP_SURF' % name,name+'_RP, 1.',
              '*Surface, type=NODE, name=%s_START_SURF' % name,stem+'_START, 1.',
              '*Coupling, constraint name=%s_COUPLING, ref node=%s_RP, surface=%s_PATCH_SURF' % (name,name,name),
              '*Distributing, weighting method=UNIFORM','1, 6',
              '*Tie, name=%s_TIE, adjust=YES' % name,name+'_START_SURF, '+name+'_RP_SURF',
              '*Transform, nset=%s_END, type=R' % stem,vec(cab['axis']+cab['local_y'])]
    s += ['*Elset, elset=SAIL_LOAD_ELEMS, instance=MEMBRANE-1, generate',
          '1, %d, 1' % len(g['elements']), '*Surface, type=ELEMENT, name=SAIL_LOAD_SURFACE',
          'SAIL_LOAD_ELEMS, SPOS','*End Assembly',
          '*Material, name=Kapton','*Density','1420.,','*Elastic','2.5e9, 0.34',
          '*Material, name=Kevlar','*Density','1440.,','*Elastic','62e9, 0.36','*Boundary']
    # Only physical cable ends are supported. No direct edge/patch U3 or springs.
    s.extend('CABLE_%s_END, 1, 3, 0.' % name.upper() for name in NAMES)
    if c['membrane_initial_stress_Pa']:
        value=c['membrane_initial_stress_Pa']
        s += ['** Retained membrane-only initial stress; NOT cable prestress',
              '*Initial Conditions, type=STRESS','MEMBRANE-1.All_Elem, %.16g, %.16g, 0., 0., 0., 0.' % (value,value)]
    return s

def static_step(name,c):
    return ['*Step, name=%s, nlgeom=YES, amplitude=RAMP, inc=10000' % name,
            '*Static, stabilize=%.16g, allsdtol=0, continue=NO' % c['stabilize'],
            '%.16g, 1., %.16g, %.16g' % (c['initial_increment'],c['minimum_increment'],c['maximum_increment'])]

def outputs():
    return ['*Output, field, frequency=10','*Node Output','U, RF, COORD',
            '*Element Output, directions=YES','S, E, EVOL',
            '*Output, history, variable=PRESELECT','*Energy Output','ALLIE, ALLSE, ALLSD, ALLKE, ETOTAL','*End Step']


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def grid_module(c):
    return load_module(Path(c['code_dir'])/'aba_grid_mesh.py', 'actual_sail_grid')


def source_mesh(c):
    nodes, quads, tris = grid_module(c).generate_grid(c['base_m'], c['height_m'], c['seed_div'])
    elements = []
    for typ, cells in (('S4', quads), ('S3', tris)):
        for cell in cells:
            elements.append({'id':len(elements)+1, 'type':typ, 'nodes':[i+1 for i in cell]})
    return {'nodes':[[float(x),float(y),0.] for x,y in nodes], 'elements':elements}


def check_source_routes(code_dir):
    tree = ast.parse((Path(code_dir)/'run_abaqus_buckle.py').read_text(encoding='utf-8-sig'))
    tables = [n.value for n in tree.body if isinstance(n, ast.Assign)
              and any(isinstance(t, ast.Name) and t.id == '_CASE_TABLE' for t in n.targets)]
    if len(tables) != 1:
        raise ValueError('Cannot identify the original case table')
    cases = {}
    for key, value in zip(tables[0].keys, tables[0].values):
        if not isinstance(value, ast.Call) or not isinstance(value.func, ast.Name) or value.func.id != 'dict':
            raise ValueError('Unexpected case table format; review source first')
        cases[ast.literal_eval(key)] = {kw.arg:ast.literal_eval(kw.value) for kw in value.keywords}
    required = {'seed':{'cables':True,'clamps':False,'live_driver':'corner','pretension':'corner2'},
                'clamp_only':{'cables':False,'clamps':True,'clamp_cable':True,
                              'live_driver':'clamp','pretension':'corner2'}}
    for family, fields in required.items():
        if any(cases.get(family,{}).get(k) != v for k,v in fields.items()):
            raise ValueError('Original family semantics changed: '+family)
    return {f:cases[f] for f in FAMILIES}


def check_config_keys(code_dir, config):
    tree = ast.parse((Path(code_dir)/'run_abaqus_buckle.py').read_text(encoding='utf-8-sig'))
    names = set()
    found = False
    for node in tree.body:
        if (isinstance(node,ast.Expr) and isinstance(node.value,ast.Call)
                and isinstance(node.value.func,ast.Attribute) and node.value.func.attr=='apply_globals'):
            found = True
            break
        if isinstance(node,ast.Assign):
            names.update(t.id for t in node.targets if isinstance(t,ast.Name))
        if isinstance(node,ast.ImportFrom):
            names.update(t.asname or t.name for t in node.names)
    if not found or set(config)-names:
        raise ValueError('Unknown source overrides: '+str(sorted(set(config)-names)))
    constants = ast.parse((Path(code_dir)/'core/constants.py').read_text(encoding='utf-8-sig'))
    element_codes = {t.id:getattr(n.value,'id',None) for n in constants.body if isinstance(n,ast.Assign)
                     for t in n.targets if isinstance(t,ast.Name) and t.id in ('ELEM_CODE_QUAD','ELEM_CODE_TRI')}
    if element_codes != {'ELEM_CODE_QUAD':'S4','ELEM_CODE_TRI':'S3'}:
        raise ValueError('Original first-order element codes changed; review before submitting')


def family_config(work, family, c):
    if family not in FAMILIES:
        raise ValueError('Only seed and clamp_only are accepted')
    # Do not inherit paper/default make_seed.py routing or quadratic source elements.
    return {'CASE':family, 'BASE':20., 'HEIGHT':10., 'THICKNESS':2.5e-6,
            'SEED_DIV':c['seed_div'], 'MESH_ORDER':1, 'EIG_MODE':'buckle',
            'INSTANCE_NAME':'MEMBRANE-1', 'CABLE_RADIUS':5e-4,
            'LEN_TOP':0.280, 'LEN_BOT':0.689, 'CLAMP_CABLE_LEN':0.5,
            'RUN_DIR_NAME':str((Path(work)/family).resolve()), 'JOB_SUFFIX':'_t25',
            'MODE_PRESTRESS':1e-4, 'DISP_GLOBAL':1e-4, 'CLAMP_DC':0.0556,
            'MODE_STABILIZATION':5e-4, 'SIGMA0':700.,
            'CLAMP_ATTACH':'patch', 'CLAMP_EXCL_R':0.21, 'RELEASE_EDGE_U3':False,
            'PERTURBATION':0.01, 'N_EIG_BUCKLE':10, 'BUCKLE_VECTORS':25,
            'BUCKLE_MAXITER':5000, 'NUMCPUS':c['cpus']}


def expected_job_name(family, cfg):
    if family not in FAMILIES or cfg['MESH_ORDER']!=1 or cfg['CLAMP_ATTACH']!='patch':
        raise ValueError('Unsupported source job-name recipe')
    value_tag = lambda v: ('%g'%float(v)).replace('+','').replace('-','m').replace('.','p')
    dc = value_tag(cfg['CLAMP_DC']) if family=='clamp_only' else '0'
    name = 'Buckle_xc%s_d%03dum_dc%s_f%03d_%s_%s_%s_normal%s%s' % (
        value_tag(.5),int(round(cfg['DISP_GLOBAL']*1e6)),dc,100,'s4','grid',family,
        '_ex%03d'%int(round(cfg['CLAMP_EXCL_R']*1000)),
        '_plv%05d'%int(round(cfg['PERTURBATION']*1e5)))
    name += cfg['JOB_SUFFIX']
    if len(name)>80:
        raise ValueError('Source job name exceeds the original 80-character limit: '+name)
    return name


def family_command(plan, work, family, launcher):
    if family not in FAMILIES:
        raise ValueError('Invalid family')
    # Four positional parameters consumed by the actual builder, not printed guesses.
    clamp_pull = 1e-4*0.0556 if family == 'clamp_only' else 0.
    return [str(launcher), 'cae', 'noGUI='+str(Path(plan['config']['code_dir'])/'run_abaqus_buckle.py'),
            '--', '--case', family, '--config', str(Path(work).resolve()/(family+'-config.json')),
            '0.5', '0.0001', format(clamp_pull,'.16g'), '0.21']


def prepare(code_dir, work, traction=None):
    code_dir = Path(code_dir).resolve()
    for relative in SOURCE_FILES:
        if not (code_dir/relative).is_file():
            raise FileNotFoundError(str(code_dir/relative))
    routes = check_source_routes(code_dir)
    c = dict(DEFAULTS, code_dir=str(code_dir), cpus=4)
    if traction is not None:
        c['traction_Pa'] = positive(traction, 'traction_Pa')
    job_names = {}
    for family in FAMILIES:
        cfg = family_config(work,family,c)
        check_config_keys(code_dir,cfg)
        job_names[family] = expected_job_name(family,cfg)
    g1 = source_mesh(c)
    g2 = geometry(c)
    work = exclusive_dir(work).resolve()
    configurations = {}
    for family in FAMILIES:
        cfg = family_config(work,family,c)
        path = work/(family+'-config.json')
        write_json(path,cfg)
        configurations[family] = sha(path)
    write_json(work/'source-mesh.json',g1)
    write_json(work/'target-geometry.json',g2)
    plan = {'schema':SCHEMA, 'config':c, 'families':list(FAMILIES), 'routes':routes,
            'source_sha256':{r:sha(code_dir/r) for r in SOURCE_FILES},
            'script_sha256':sha(__file__), 'family_config_sha256':configurations,
            'expected_job_names':job_names,
            'source_mesh_sha256':digest(g1), 'target_geometry_sha256':digest(g2),
            'recipe':{'source_order':1, 'target_order':2,
                      'extract_count':{'seed':4,'clamp_only':2},
                      'selected_table_modes':{'seed':[1,2],'clamp_only':[1,2]},
                      'family_weights':{'seed':1.,'clamp_only':1.},
                      'normalization':'per-mode max abs U3 = 1; peak sign positive',
                      'transfer':'shared-edge endpoint arithmetic mean; no re-normalization',
                      'amplitude_t':c['imperfection_amplitude_t']},
            'native_submissions_at_preparation':0}
    write_json(work/'plan.json',plan)
    return {'work':str(work),'plan_sha256':sha(work/'plan.json'),
            'source_nodes':len(g1['nodes']), 'target_nodes':len(g2['nodes']),
            'source_types':sorted({e['type'] for e in g1['elements']}),
            'target_types':sorted({e['type'] for e in g2['elements']}),
            'cable_strokes_m':{b['name']:b['total_stroke_m'] for b in g2['cables']},
            'job_names':job_names, 'native_submissions':0}


def verify_plan(work):
    work = Path(work).resolve()
    plan = read_json(work/'plan.json')
    if plan.get('schema') != SCHEMA or plan.get('families') != list(FAMILIES):
        raise ValueError('Not a two-family plan')
    if plan.get('script_sha256') != sha(__file__):
        raise ValueError('Script changed since preparation; prepare a fresh attempt')
    for r in SOURCE_FILES:
        if sha(Path(plan['config']['code_dir'])/r) != plan['source_sha256'].get(r):
            raise ValueError('Original source changed: '+r)
    for family in FAMILIES:
        cfgfile = work/(family+'-config.json')
        if (sha(cfgfile) != plan['family_config_sha256'].get(family)
                or read_json(cfgfile) != family_config(work,family,plan['config'])):
            raise ValueError('Family configuration changed: '+family)
    if digest(read_json(work/'source-mesh.json')) != plan['source_mesh_sha256']:
        raise ValueError('Source mesh changed')
    if digest(read_json(work/'target-geometry.json')) != plan['target_geometry_sha256']:
        raise ValueError('Target geometry changed')
    return plan


def native_artifacts(directory):
    directory = Path(directory)
    odbs = list(directory.glob('*.odb'))
    if len(odbs) != 1 or list(directory.glob('*.lck')):
        raise ValueError('Need exactly one completed, unlocked ODB in the fresh family directory')
    stem = odbs[0].with_suffix('')
    files = [stem.with_suffix(s) for s in ('.inp','.odb','.sta','.msg','.dat')]
    if any(not p.is_file() or p.stat().st_size == 0 for p in files):
        raise ValueError('Incomplete native artifact set')
    sta = stem.with_suffix('.sta').read_text(errors='replace').upper()
    messages = '\n'.join(stem.with_suffix(s).read_text(errors='replace') for s in ('.msg','.dat'))
    if 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' not in sta or re.search(r'\*\*\*\s*ERROR',messages,re.I):
        raise ValueError('Native analysis did not complete cleanly')
    return {'job':stem.name, 'artifacts':{p.name:sha(p) for p in files}}


def run_family(work, family, launcher, approved_plan, approve=False, timeout=7200):
    if not approve:
        raise ValueError('Native analysis requires --approve-native and exact --approved-plan')
    work = Path(work).resolve()
    plan = verify_plan(work)
    if family not in FAMILIES or sha(work/'plan.json') != approved_plan:
        raise ValueError('Approval/family mismatch')
    launcher = Path(launcher).resolve()
    if not launcher.is_file() or timeout <= 0:
        raise ValueError('Launcher must exist and timeout must be positive')
    directory = exclusive_dir(work/family)
    command = family_command(plan,work,family,launcher)
    start = {'kind':'native-family-attempt','family':family,'plan_sha256':approved_plan,
             'command':command,'started_ns':time.time_ns()}
    write_json(directory/'attempt.json',start)
    process = None
    try:
        with (directory/'launcher.log').open('xb') as log:
            process = subprocess.Popen(command, cwd=plan['config']['code_dir'], stdout=log,
                                       stderr=subprocess.STDOUT,start_new_session=(os.name!='nt'))
            try:
                rc = process.wait(timeout=timeout)
            except BaseException:
                if os.name == 'nt':
                    subprocess.run(['taskkill','/PID',str(process.pid),'/T','/F'],
                                   stdout=log,stderr=subprocess.STDOUT,timeout=30)
                else:
                    os.killpg(process.pid,signal.SIGKILL)
                process.wait(timeout=30)
                raise
        if rc != 0:
            raise RuntimeError('Launcher failed, status=%s; no retry'%rc)
        verify_plan(work)
        artifacts = native_artifacts(directory)
        if artifacts['job'] != plan['expected_job_names'][family]:
            raise ValueError('Actual source job name differs from the prepared recipe')
        receipt = dict(start, kind='completed-native-family', completed=True,
                       returncode=rc, finished_ns=time.time_ns(), **artifacts)
        write_json(directory/'run-receipt.json',receipt)
        return receipt
    except BaseException as exc:
        write_json(directory/'failure.json',{'error':str(exc),'attempt_retained':True})
        raise


def verify_family_run(work, family):
    work = Path(work).resolve()
    plan = verify_plan(work)
    if family not in FAMILIES:
        raise ValueError('Invalid family')
    directory = work/family
    r = read_json(directory/'run-receipt.json')
    if (r.get('kind') != 'completed-native-family' or r.get('family') != family
            or r.get('completed') is not True or r.get('returncode') != 0
            or r.get('plan_sha256') != sha(work/'plan.json')):
        raise ValueError('Native receipt mismatch')
    observed = native_artifacts(directory)
    if (observed['artifacts'] != r.get('artifacts') or observed['job'] != r.get('job')
            or observed['job'] != plan['expected_job_names'][family]):
        raise ValueError('Native outputs changed since completion')
    return plan, r


def normalize(values, labels):
    if set(values) != set(labels):
        raise ValueError('Missing, duplicate or foreign node coverage')
    if not all(len(v)==3 and all(math.isfinite(float(x)) for x in v) for v in values.values()):
        raise ValueError('Nonfinite or malformed displacement')
    maximum = max(abs(float(x)) for v in values.values() for x in v)
    # Retain field iteration order for equal peaks, as in aba_mode_from_odb.py.
    key = max(values, key=lambda lab:abs(values[lab][2]))
    zmax = abs(values[key][2])
    if maximum == 0 or zmax/maximum < 1e-3:
        return None
    sign = 1. if values[key][2] >= 0 else -1.
    return {lab:sign*values[lab][2]/zmax for lab in labels}


def strict_eigenvalue_ids(text):
    """Keep .dat mode IDs; reject gaps/duplicates instead of ordinal relabeling."""
    pattern = re.compile(r'^\s*(\d+)\s+([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)\s*$')
    values = {}
    active = False
    for line in text.splitlines():
        compact = re.sub(r'[^A-Z0-9]','',line.upper())
        if 'MODENO' in compact and ('EIGENVALUE' in compact or 'BUCKLINGFACTOR' in compact):
            active = True
            continue
        if not active or not line.strip():
            continue
        match = pattern.match(line)
        if match:
            mode = int(match.group(1))
            value = float(match.group(2).replace('D','E').replace('d','e'))
            if mode != len(values)+1 or not math.isfinite(value):
                raise ValueError('Non-contiguous, duplicate or nonfinite .dat mode row')
            values[mode] = value
        elif values:
            active = False
        elif set(line.strip())-set('-_= '):
            raise ValueError('Unrecognized .dat eigenvalue table row')
    if not values:
        raise ValueError('Missing numbered .dat eigenvalue table; no ordinal fallback')
    return values


def extract_family(work, family, allow_read=False):
    if not allow_read:
        raise ValueError('Actual ODB access requires --allow-odb-read')
    work = Path(work).resolve()
    plan, receipt = verify_family_run(work,family)
    directory = work/family
    if (directory/'modes.txt').exists() or (directory/'modes.json').exists():
        raise FileExistsError('Extraction already exists; do not overwrite')
    g = read_json(work/'source-mesh.json')
    labels = list(range(1,len(g['nodes'])+1))
    path = directory/(receipt['job']+'.odb')
    from odbAccess import openOdb
    from abaqusConstants import NODAL, DOUBLE_PRECISION
    # Use the existing .dat eigenvalue parser; never call frameValue an eigenvalue.
    parser = load_module(Path(plan['config']['code_dir'])/'coalescence_check.py','actual_eigen_parser')
    dat_text = path.with_suffix('.dat').read_text(errors='replace')
    eigenvalues = strict_eigenvalue_ids(dat_text)
    original_values = [float(x) for x in parser.parse_eigenvalues(dat_text)]
    if original_values != list(eigenvalues.values()):
        raise ValueError('Original .dat parser disagrees with explicit numbered rows')
    odb = openOdb(path=str(path),readOnly=True)
    try:
        inst = odb.rootAssembly.instances['MEMBRANE-1']
        coords = {int(n.label):tuple(n.coordinates) for n in inst.nodes}
        if set(coords) != set(labels) or any(len(coords[k]) != 3 or
                any(not math.isfinite(a) or abs(a-b)>1e-6 for a,b in zip(coords[k],g['nodes'][k-1])) for k in labels):
            raise ValueError('Source ODB node coordinates/labels mismatch')
        actual = {(int(e.label),str(e.type),tuple(e.connectivity)) for e in inst.elements}
        expected = {(e['id'],e['type'],tuple(e['nodes'])) for e in g['elements']}
        if actual != expected:
            raise ValueError('Expected first-order S4/S3 topology')
        cable_instances = {k.upper() for k in odb.rootAssembly.instances.keys() if 'CABLE' in k.upper()}
        names = ('Top','Right','Left') if family=='seed' else ('CL','CR')
        if cable_instances != {'INST_CABLE_'+n.upper() for n in names}:
            raise ValueError('ODB cable hardware does not match the source family')
        modes, meta, seen = {}, {}, set()
        frames = odb.steps['Step-Buckle'].frames
        frame_ids = [int(frame.mode) for frame in frames if int(frame.mode)>0]
        if len(frame_ids)!=len(set(frame_ids)) or set(frame_ids)!=set(eigenvalues):
            raise ValueError('ODB native mode IDs do not match the complete .dat table')
        for index, frame in enumerate(frames):
            raw_id = int(frame.mode)
            if raw_id <= 0:
                continue
            if raw_id in seen or raw_id > len(eigenvalues):
                raise ValueError('Duplicate mode or missing matching .dat eigenvalue')
            seen.add(raw_id)
            if len(seen)>40:
                break
            values = {}
            for value in frame.fieldOutputs['U'].getSubset(region=inst,position=NODAL).values:
                lab = int(value.nodeLabel)
                if value.position != NODAL or lab in values or value.instance.name.upper()!=inst.name.upper():
                    raise ValueError('Duplicate/non-nodal/foreign-instance field value')
                data = value.dataDouble if value.precision==DOUBLE_PRECISION else value.data
                values[lab] = tuple(float(x) for x in data[:3])
            normalized = normalize(values,labels)
            if normalized is None:
                continue
            ordinal = len(modes)+1
            modes[ordinal] = normalized
            meta[ordinal] = {'native_mode':raw_id,'frame_index':index,
                             'eigenvalue':eigenvalues[raw_id], 'description':str(frame.description)}
            if ordinal >= plan['recipe']['extract_count'][family]:
                break
        if len(modes)<2:
            raise ValueError('Each family needs at least two usable modes')
    finally:
        odb.close()
    verify_family_run(work,family)
    # Match the existing table precision before invoking its strict round-trip checker.
    lines = ['# source='+str(path),'# step=Step-Buckle','# instance=MEMBRANE-1']
    for mode, values in modes.items():
        lines.append('MODE %d'%mode)
        lines.extend('%d %.9e'%(lab,values[lab]) for lab in labels)
    table = directory/'modes.txt'
    table.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    result = {'kind':'native-family-modes','family':family,'plan_sha256':sha(work/'plan.json'),
              'source_run_receipt_sha256':sha(directory/'run-receipt.json'),
              'source_mesh_sha256':plan['source_mesh_sha256'], 'table_sha256':sha(table),
              'table_to_native_mode':meta,'actual_odb_read_completed':True}
    write_json(directory/'modes.json',result)
    return result


def interpolate_tables(c, g1, g2, tables):
    """Existing interp_mode_table.py midpoint rule, with full topology/coverage gates."""
    n1, n2 = len(g1['nodes']),len(g2['nodes'])
    if g2['nodes'][:n1] != g1['nodes']:
        raise ValueError('Corner coordinates/labels differ')
    if len(g1['elements']) != len(g2['elements']):
        raise ValueError('Element count differs')
    mid = {}
    for source, target in zip(g1['elements'],g2['elements']):
        k = 4 if source['type']=='S4' else 3
        expected_type = 'S8R5' if k==4 else 'STRI65'
        if target['type']!=expected_type or target['id']!=source['id'] or target['nodes'][:k]!=source['nodes']:
            raise ValueError('Source-to-target ordered connectivity differs')
        if len(target['nodes']) != 2*k:
            raise ValueError('Incomplete quadratic connectivity')
        for i, lab in enumerate(target['nodes'][k:]):
            pair = tuple(sorted((source['nodes'][i],source['nodes'][(i+1)%k])))
            if lab in mid and mid[lab] != pair:
                raise ValueError('Inconsistent shared-edge ownership')
            mid[lab] = pair
            expected = [(a+b)*.5 for a,b in zip(g1['nodes'][pair[0]-1],g1['nodes'][pair[1]-1])]
            if any(abs(a-b)>1e-12 for a,b in zip(expected,g2['nodes'][lab-1])):
                raise ValueError('Midside geometry mismatch')
    if set(mid)!=set(range(n1+1,n2+1)) or set(tables)!={1,2,3,4}:
        raise ValueError('Missing midsides or not exactly 2+2 modes')
    result = {}
    for mode, source in tables.items():
        if set(source)!=set(range(1,n1+1)) or not all(math.isfinite(v) for v in source.values()):
            raise ValueError('Incomplete/nonfinite source table')
        values = dict(source)
        for lab,(a,b) in mid.items():
            values[lab] = .5*(source[a]+source[b])
        result[mode] = values
    return result


def analysis_text(c,g,dz):
    if len(dz)!=len(g['nodes']) or not all(math.isfinite(v) for v in dz) or not any(dz):
        raise ValueError('Nonzero fully covered native-source imperfection required')
    text = model_lines(c,g,dz)+static_step('ACT-P',c)+['*Boundary']
    text += ['CABLE_%s_END, 1, 1, %.16g'%(b['name'].upper(),b['total_stroke_m']) for b in g['cables']]
    text += outputs()+static_step('ACT-N',c)
    text += ['*Dsload, op=MOD, follower=NO, constant resultant=NO',
             'SAIL_LOAD_SURFACE, TRVEC, %.16g, %s'%(c['traction_Pa'],vec(c['traction_direction_global']))]
    return '\n'.join(text+outputs())+'\n'


def build_analysis(work):
    work = Path(work).resolve()
    plan = verify_plan(work)
    for family in FAMILIES:
        verify_family_run(work,family)
        d = work/family
        m = read_json(d/'modes.json')
        if (m.get('kind')!='native-family-modes' or m.get('family')!=family
                or m.get('actual_odb_read_completed') is not True
                or m.get('plan_sha256')!=sha(work/'plan.json')
                or m.get('source_mesh_sha256')!=plan['source_mesh_sha256']
                or m.get('source_run_receipt_sha256')!=sha(d/'run-receipt.json')
                or m.get('table_sha256')!=sha(d/'modes.txt')):
            raise ValueError('Family mode provenance mismatch: '+family)
    out = exclusive_dir(work/'analysis')
    code = Path(plan['config']['code_dir'])
    sys.path.insert(0,str(code))
    try:
        combiner = load_module(code/'combine_mode_tables.py','actual_mode_combiner')
        if combiner.load_mode_table is None:
            raise ValueError('Original table loader unavailable; cannot skip verification')
        combined = out/'modes_2p2.txt'
        with contextlib.redirect_stdout(io.StringIO()) as log:
            rc = combiner.main(['combine_mode_tables.py',str(combined)] +
                               ['1.0:%s:1,2'%(work/f/'modes.txt') for f in FAMILIES])
        (out/'combiner.log').write_text(
            'NOTE: Original combiner summary assumes 5 um thickness. It is NOT the target amplitude.\n'
            'The actual 2.5 um target and applied amplitude are recorded in manifest.json.\n'+log.getvalue(),
            encoding='utf-8')
        if rc != 0:
            raise ValueError('Original combiner round-trip failed')
        tables,_ = combiner.read_table(str(combined))
    finally:
        sys.path.pop(0)
    g1 = read_json(work/'source-mesh.json')
    g2 = read_json(work/'target-geometry.json')
    transferred = interpolate_tables(plan['config'],g1,g2,tables)
    # Exactly as the original HF: add all four patterns with a common amplitude.
    c = plan['config']
    amp = c['thickness_m']*c['imperfection_amplitude_t']
    dz = [amp*sum(transferred[m][lab] for m in (1,2,3,4)) for lab in range(1,len(g2['nodes'])+1)]
    inp = out/'actual_sail.inp'
    inp.write_text(analysis_text(c,g2,dz),encoding='ascii')
    report = {'kind':'two-family-nonlinear-input','plan_sha256':sha(work/'plan.json'),
              'deck_sha256':sha(inp),'mode_table_sha256':sha(combined),
              'source_table_sha256':{f:sha(work/f/'modes.txt') for f in FAMILIES},
              'source_order':1,'target_order':2,'source_modes_per_family':2,
              'target_nodes':len(g2['nodes']),'max_abs_imperfection_m':max(map(abs,dz)),
              'thickness_m':c['thickness_m'],
              'imperfection_amplitude_t_per_mode':c['imperfection_amplitude_t'],
              'cable_strokes':g2['cables'],'nonlinear_native_submissions':0,
              'native_validation':'not_performed; input generation only'}
    write_json(out/'manifest.json',report)
    return {'input':str(inp),**report}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command',required=True)
    p = commands.add_parser('prepare',help='No Abaqus: freeze sources/configs and both mesh orders')
    p.add_argument('--code-dir',required=True)
    p.add_argument('--work',required=True)
    p.add_argument('--traction-pa',type=float)
    p = commands.add_parser('run-family',help='One separately authorized original CAE+solver invocation')
    p.add_argument('--work',required=True)
    p.add_argument('--family',choices=FAMILIES,required=True)
    p.add_argument('--abaqus',required=True)
    p.add_argument('--approve-native',action='store_true')
    p.add_argument('--approved-plan',required=True)
    p.add_argument('--timeout-seconds',type=int,default=7200)
    p = commands.add_parser('extract-family',help='Separately authorized read-only Abaqus Python extraction')
    p.add_argument('--work',required=True)
    p.add_argument('--family',choices=FAMILIES,required=True)
    p.add_argument('--allow-odb-read',action='store_true')
    p = commands.add_parser('build-analysis',help='No solver: combine original tables and write nonlinear INP')
    p.add_argument('--work',required=True)
    a = parser.parse_args(argv)
    if a.command=='prepare':
        result = prepare(a.code_dir,a.work,a.traction_pa)
    elif a.command=='run-family':
        result = run_family(a.work,a.family,a.abaqus,a.approved_plan,a.approve_native,a.timeout_seconds)
    elif a.command=='extract-family':
        result = extract_family(a.work,a.family,a.allow_odb_read)
    else:
        result = build_analysis(a.work)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()