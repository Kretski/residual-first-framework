#!/usr/bin/env python3
"""D1A-POST02: frozen descriptive readback; never executes historical workers."""
import argparse
import ast
import datetime as dt
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys

REPO = Path('/mnt/d/research/rff_k4_b2_20261122_042506/residual-first-framework')
AUDIT = Path('/mnt/d/research/O4c_Independent_Validation/audit')
RUN = AUDIT / 'D1A_statistical_pilot_v1_1_recovery'
OUT = AUDIT / 'D1A_POST02_belt_readback_v1'
NAME = 'd1a_post02_belt_readback_v1.py'
PLAN = 'PROTOCOL.md'
MANIFEST = 'FREEZE.sha256'
PREFIX = 'scanner/gw/validation/o4c_d1_engineering'
TAG = 'v3.0-stopped-0-edge'
TAG_COMMIT = 'a6486bd4fc2047224cf193773a021ee8cb005ba1'
RECOVERY = '6c45b1a5b909c057525afb7b228f1210cd7cf2bc'
PILOT = '864764f48c47ab173ef43091f36ff486f27e0505'
REPORT_HASH = '72ee156f1096a96670ea80045c1a87286ab03b8cd19868b1a1812cf6902cff45'
TRUTHS = [0,.5,-.5,1,-1,2,-2,4,-4,8,-8]
LOW, HIGH = .8, 1.25
PROTOCOL = '''# D1A-POST02 — historical belt readback v1.0

Second numbered post-closure diagnostic, separate from the closed D1-A pilot.
One readback invocation after a separate freeze and explicit approval. The prior
D1-A report, original v3.0 STOP and FURTHER_WORK_NO_D1B remain unchanged. H0 did
not reproduce historical Confirmation (40/40 vs 15/400); cause unresolved.
No generation, resampling, fitting, scanning, replay, threshold modification,
strain or O4c access, repository writes, or scientific qualification authorized.
Only this new audit directory may receive protocol, source, hashes and receipts.

Prespecified read order and comparisons:
1. Verify pinned report and Git identities. Read bytes of each historical NPZ,
   compute SHA-256, compare against explicit artifact digest references, if any,
   in FREEZE_v3.0.json and v3_belts.log (exact filename SHA-256 declarations).
   Compare embedded code_sha256_v3/status to the freeze and historical rule-0
   report; compare the rounded c_A/c_B ranges and level count to the official
   log line. The code freeze is not an artifact hash. Where there is no archived
   NPZ digest, label provenance METADATA_CONSISTENT_UNAUTHENTICATED; allow only
   conditional description. Any conflicting reference or metadata stops readback.
2. Check exactly 321 finite strictly increasing grid points, 11 unique in-range
   truth indices, and finite thresholds. Compute canonical little-endian float64
   grid SHA-256, index SHA-256 (little-endian int64), and compare exact numeric
   grids/ordered indices with pilot report. Internal interpolation must agree at
   relative tolerance 1e-12 (zero absolute tolerance). Different grid/indices:
   NOT_COMPARABLE for that cohort; do not interpolate between grids post hoc.
3. For each cohort, A and B separately, compare historical c_A/c_B at all 11
   levels with H0 A/B thresholds at the identical truth indices. Include nominal
   truth and actual Lambda. Include boundary and null thresholds descriptively.
4. Positive denominator required for ratio H0/historical. Screen inclusive band
   [0.8, 1.25], fixed before reading data, all 22 ratios per cohort. All inside:
   SIMILAR_BY_DESCRIPTIVE_BAND. Any outside: THRESHOLD_DIFFERENCE_PRESENT.
   Zero denominator: RATIO_UNDEFINED. These are engineering descriptive rules,
   not hypothesis tests, equivalence claims, or causal explanation of edge rates.
   Even a large threshold difference does not establish cause. A grid mismatch
   is a structural difference, not permission to change grid. No new fits.
5. Read frozen source only: historical trial_data, pilot v1 worker and recovery
   worker nz assignment. Compare normal-component scaling syntactically; if all
   use N(0,1) independent real and imaginary draws, E|z|^2=2 in all three.
   No Monte Carlo draws. This checks explicit Gaussian scaling only, not the
   full whitening, calibration, A/B pairing or waveform population.

All outcomes retain FURTHER_WORK_NO_D1B; no automatic continuation and no new
scientific claim. The exact historical replay remains unperformed, and cannot
be done from belts alone. A later W0 plan needs its own review. Report input
hashes, full numerical table and outcomes; preserve failed readback too.
'''

def req(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def write_new(p, data):
    with p.open('xb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())

def jbytes(x):
    return (json.dumps(x, indent=2, allow_nan=False, sort_keys=True)+'\n').encode()

def freeze_bytes(code, plan):
    return f'{sha(code)}  {NAME}\n{sha(plan)}  {PLAN}\n'.encode()

def prepare():
    # No historical inputs, Git reports or belts are opened in preparation.
    OUT.mkdir(exist_ok=False)
    code = Path(__file__).read_bytes()
    plan = PROTOCOL.encode()
    mf = freeze_bytes(code, plan)
    write_new(OUT / NAME, code)
    write_new(OUT / PLAN, plan)
    write_new(OUT / MANIFEST, mf)
    print(json.dumps({'status':'POST02_PLAN_FROZEN_NOT_RUN','output':str(OUT),
        'freeze_sha256':sha(mf),'source_sha256':sha(code),'protocol_sha256':sha(plan),
        'historical_belts_opened':False,'new_simulations':0},indent=2))

def git(*args):
    return subprocess.check_output(['git','-C',str(REPO),*args],
        env=dict(os.environ,GIT_OPTIONAL_LOCKS='0'),timeout=120)

def blob(ref, name):
    return git('show',f'{ref}:{name}')

def find_artifact_digests(freeze, log, name):
    # Only explicit filename/digest pairs; never infer from code hash labels.
    hits = []
    def walk(v):
        if isinstance(v,dict):
            for k,x in v.items():
                if Path(k).name==name and isinstance(x,str) and re.fullmatch('[a-fA-F0-9]{64}',x):
                    hits.append(('FREEZE_v3.0.json',x.lower()))
                walk(x)
        elif isinstance(v,list):
            for x in v: walk(x)
    walk(freeze)
    for line in log.splitlines():
        m = re.fullmatch(r'\s*([a-fA-F0-9]{64})\s+\*?([^\s]+)\s*',line)
        if m and Path(m[2]).name==name:
            hits.append(('v3_belts.log',m[1].lower()))
    return hits

def nz_expr(source, fn):
    tree = ast.parse(source)
    functions = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==fn]
    req(len(functions)==1, 'Missing or duplicate function: '+fn)
    nodes = [n.value for n in ast.walk(functions[0]) if isinstance(n,ast.Assign)
             and any(isinstance(t,ast.Name) and t.id=='nz' for t in n.targets)]
    req(len(nodes)==1,'Missing or duplicate noise assignment: '+fn)
    return nodes[0]

def noise_check(sources):
    specs = [('historical','trial_data','{i: rng.normal(size=len(p.fb)) + 1j * rng.normal(size=len(p.fb)) for i in p.ifos}'),
             ('pilot_v1','worker','{i: nr.normal(size=len(fb)) + 1j * nr.normal(size=len(fb)) for i in ifos}'),
             ('recovery_v1_1','worker','{i: nr.normal(size=len(fb)) + 1j * nr.normal(size=len(fb)) for i in ifos}')]
    rows = {}
    for label, fn, expression in specs:
        node = nz_expr(sources[label].decode('utf-8'),fn)
        match = ast.dump(node,include_attributes=False)==ast.dump(ast.parse(expression,mode='eval').body,include_attributes=False)
        rows[label]={'expression':ast.unparse(node),'matches_unit_component_definition':match,
                     'source_sha256_raw':sha(sources[label])}
    matched = all(x['matches_unit_component_definition'] for x in rows.values())
    return {'sources':rows,'status':'SAME_EXPLICIT_UNIT_COMPONENT_SCALING' if matched else 'DIFFERENCE_OR_UNRESOLVED',
            'expected_complex_second_moment':2.0 if matched else None,
            'full_noise_pipeline_equivalence_established':False}

def read_belt(c, historical, log, r, np):
    name = f'v3_belts_{c}.npz'
    p = Path.home() / 'gw' / name
    raw = p.read_bytes()
    digest = sha(raw)
    refs = find_artifact_digests(historical,log,name)
    req(all(h==digest for _,h in refs),'Archived digest conflict: '+name)
    with np.load(io.BytesIO(raw),allow_pickle=False) as z:
        expected = {'grid','tix','sig_cat','c_A','c_B','cgrid_A','cgrid_B','code_sha256_v3','status'}
        req(expected.issubset(z.files),'NPZ keys: '+name)
        grid = np.asarray(z['grid'],dtype='<f8'); ti0=z['tix']; ti=np.asarray(ti0,dtype='<i8')
        req(np.array_equal(ti0,ti),'Noninteger truth indices')
        code = str(z['code_sha256_v3'].item()); status=str(z['status'].item())
        sig = float(z['sig_cat'].item())
        vals={w:np.asarray(z['c_'+w],dtype='<f8') for w in 'AB'}
        bands={w:np.asarray(z['cgrid_'+w],dtype='<f8') for w in 'AB'}
    req(code==historical['code_sha256_v3'] and status=='official-v3','NPZ code/status mismatch: '+name)
    req(grid.shape==(321,) and np.isfinite(grid).all() and (np.diff(grid)>0).all(),'Invalid grid')
    req(ti.shape==(11,) and len(set(ti.tolist()))==11 and (ti>=0).all() and (ti<321).all(),'Invalid truth indices')
    req(np.isfinite(sig) and sig>0,'Invalid sigma_cat')
    for w in 'AB':
        v,b=vals[w],bands[w]; order=np.argsort(ti)
        req(v.shape==(11,) and b.shape==(321,) and np.isfinite(v).all() and np.isfinite(b).all() and (v>=0).all() and (b>=0).all(),'Invalid thresholds')
        req(np.allclose(b,np.interp(np.arange(321),ti[order],v[order]),rtol=1e-12,atol=0),'Historical interpolation mismatch')
    logged=f'{c}: belts at {len(ti)} truths; c_A {vals["A"].min():.2f}-{vals["A"].max():.2f}, c_B {vals["B"].min():.2f}-{vals["B"].max():.2f}; written {name} (status {status})'
    req(logged in [s.strip() for s in log.splitlines()],'Official log range mismatch: '+name)
    gg=r['lineage']['grid'][c]; new_grid=np.asarray(gg['grid'],dtype='<f8'); new_ti=np.asarray(gg['truth_indices'],dtype='<i8')
    req(new_grid.shape==(321,) and new_ti.shape==(11,),'Pilot geometry mismatch')
    equal_grid=np.array_equal(grid,new_grid); equal_ti=np.array_equal(ti,new_ti)
    result={'input':name,'npz_sha256':digest,'archived_digest_references':refs,
      'provenance':'ARTIFACT_SHA256_MATCH' if refs else 'METADATA_CONSISTENT_UNAUTHENTICATED',
      'embedded_code_sha256':code,'embedded_status':status,'matching_log_line':logged,
      'grid_points':len(grid),'historical_grid_sha256_le_f64':sha(grid.tobytes()),'H0_grid_sha256_le_f64':sha(new_grid.tobytes()),
      'historical_truth_indices_sha256_le_i64':sha(ti.tobytes()),'H0_truth_indices_sha256_le_i64':sha(new_ti.tobytes()),
      'grid_exact_equal':bool(equal_grid),'truth_indices_exact_equal':bool(equal_ti),
      'grid_max_abs_difference':float(np.max(np.abs(grid-new_grid))),
      'historical_truth_indices':ti.tolist(),'H0_truth_indices':new_ti.tolist(),
      'historical_sigma_cat':sig,'H0_sigma_cat':gg['sigma_cat'],'rows':[],'boundary_and_null':{}}
    require_same = equal_grid and equal_ti
    if require_same:
        ratios=[]; undefined=False
        for w in 'AB':
            h0=np.asarray(r['results'][c]['thresholds']['H0'][w],dtype='<f8')
            req(h0.shape==(321,) and np.isfinite(h0).all() and (h0>=0).all(),'H0 threshold invalid')
            result['boundary_and_null'][w]={label:{'historical':float(bands[w][k]),'H0':float(h0[k])} for label,k in [('left',0),('zero',int(ti[0])),('right',320)]}
            for lv,(t,old) in enumerate(zip(ti,vals[w])):
                x=float(h0[t]); old=float(old); ratio=x/old if old>0 else None
                undefined |= ratio is None
                inside = LOW<=ratio<=HIGH if ratio is not None else None
                if inside is not None: ratios.append(inside)
                result['rows'].append({'subspace':w,'level':lv,'nominal_truth_sigma_cat':TRUTHS[lv],
                    'grid_index':int(t),'lambda':float(grid[t]),'historical':old,'H0':x,'H0_over_historical':ratio,'within_band':inside})
        result['ratios_within_band']=sum(ratios); result['ratios_defined']=len(ratios)
        result['screen']='RATIO_UNDEFINED' if undefined else ('SIMILAR_BY_DESCRIPTIVE_BAND' if all(ratios) else 'THRESHOLD_DIFFERENCE_PRESENT')
    else:
        result['screen']='NOT_COMPARABLE_GRID_OR_TRUTH_MISMATCH'
    req(sha(p.read_bytes())==digest,'Input changed while reading: '+name)
    return result

def compare(expected_freeze):
    req(Path(__file__).resolve()==(OUT/NAME).resolve(),'Run only the frozen copy')
    mf=(OUT/MANIFEST).read_bytes(); code=(OUT/NAME).read_bytes(); plan=(OUT/PLAN).read_bytes()
    req(sha(mf)==expected_freeze.lower() and mf==freeze_bytes(code,plan) and plan==PROTOCOL.encode(),'Freeze mismatch')
    req(not any((OUT/n).exists() for n in ['ATTEMPT.json','READBACK.json','READBACK.sha256']),'Preserve prior attempt')
    # Git/report identity checks before any historical NPZ is opened.
    head=git('rev-parse','HEAD').decode().strip()
    req(head.startswith('afd8041') and git('branch','--show-current').decode().strip()=='o4c-d1-engineering','Unexpected repository HEAD/branch')
    req(git('rev-parse',TAG+'^{commit}').decode().strip()==TAG_COMMIT,'Historical tag moved')
    report_raw=(RUN/'report.json').read_bytes(); req(sha(report_raw)==REPORT_HASH,'Report hash mismatch')
    r=json.loads(report_raw)
    req(r['lineage']['freeze_commit']==RECOVERY and r['disposition']['decision']=='FURTHER_WORK_NO_D1B' and r['scans']==91520,'Report lineage/disposition')
    req(r['lineage']['config']['truths_sigma_cat']==TRUTHS,'Truth schedule mismatch')
    req(r['o4c_access'] is False and r['qualification_authorized'] is False,'Scope changed')
    write_new(OUT/'ATTEMPT.json',jbytes({'started_utc':utc(),'freeze_sha256':sha(mf),'head':head,'new_simulations':0}))
    result={'stage':'D1A-POST02','started_utc':utc(),'freeze_sha256':sha(mf),'head':head,'report_sha256':REPORT_HASH,
        'cohorts':{},'exact_historical_replay_performed':False,'causality_established':False,'qualification_authorized':False,
        'o4c_access':False,'strain_access':False,'new_simulations':0,'decision':'FURTHER_WORK_NO_D1B',
        'open_question':'H0 does not reproduce historical Confirmation (40/40 vs 15/400). Cause unresolved.',
        'ratio_band':[LOW,HIGH]}
    try:
        import numpy as np
        oldf=blob(TAG,'scanner/gw/FREEZE_v3.0.json'); old=json.loads(oldf)
        logb=blob(TAG,'scanner/gw/v3_belts.log'); log=logb.decode()
        ruleb=blob(TAG,'scanner/gw/v3_rule0.json'); rule=json.loads(ruleb)
        req(rule['code_sha256_v3']==old['code_sha256_v3'] and rule['status']=='official-v3','Historical rule0 metadata')
        result['historical_records_sha256']={'freeze':sha(oldf),'belt_log':sha(logb),'rule0':sha(ruleb)}
        hist=blob(TAG,'scanner/gw/module3_run.py'); req(sha(hist.replace(b'\r\n',b'\n'))==old['module3_run_sha256'],'Historical driver hash')
        pc='code/d1a_statistical_pilot_v1.py'; rc='code/d1a_statistical_pilot_v1_1_recovery.py'
        pilot=blob(PILOT,PREFIX+'/'+pc); recovery=blob(RECOVERY,PREFIX+'/'+rc)
        req(sha(pilot)==r['lineage']['pilot_file_hashes'][pc],'Pilot code hash')
        req(sha(recovery)==r['lineage']['memory_recovery']['file_hashes'][rc],'Recovery code hash')
        for c in ('search','confirm'):
            result['cohorts'][c]=read_belt(c,old,log,r,np)
        result['noise_scaling']=noise_check({'historical':hist,'pilot_v1':pilot,'recovery_v1_1':recovery})
        req(sha((RUN/'report.json').read_bytes())==REPORT_HASH,'Report changed during readback')
        req(git('rev-parse','HEAD').decode().strip()==head,'HEAD changed during readback')
        result['status']='POST02_READBACK_COMPLETE_REVIEW_REQUIRED'
    except Exception as e:
        result['status']='POST02_READBACK_BLOCKED'; result['blocker']=f'{type(e).__name__}: {e}'
    result['finished_utc']=utc()
    data=jbytes(result)
    write_new(OUT/'READBACK.json',data)
    write_new(OUT/'READBACK.sha256',f'{sha(data)}  READBACK.json\n'.encode())
    # Summary includes every requested ratio; full values are already preserved.
    print(json.dumps({'status':result['status'],'output':str(OUT/'READBACK.json'),'report_sha256':sha(data),
        'blocker':result.get('blocker'),'cohort_screens':{c:{k:v[k] for k in ('provenance','grid_exact_equal','truth_indices_exact_equal','screen')} for c,v in result['cohorts'].items()},
        'noise':result.get('noise_scaling'),'decision':result['decision'],'new_simulations':0},indent=2))
    for c,v in result['cohorts'].items():
        print('\n'+c.upper()+': subspace level historical H0 H0/old')
        for row in v['rows']:
            ratio=row['H0_over_historical']
            print(row['subspace'],row['level'],f"{row['historical']:.8g}",f"{row['H0']:.8g}",f'{ratio:.6g}' if ratio is not None else 'UNDEFINED')
    return 0 if result['status']=='POST02_READBACK_COMPLETE_REVIEW_REQUIRED' else 2

def main():
    p=argparse.ArgumentParser(description=__doc__)
    modes=p.add_mutually_exclusive_group(required=True)
    modes.add_argument('--prepare',action='store_true')
    modes.add_argument('--compare-readonly',action='store_true')
    p.add_argument('--expected-freeze-sha256')
    args=p.parse_args()
    if args.prepare:
        prepare(); return 0
    req(args.expected_freeze_sha256 and re.fullmatch('[a-fA-F0-9]{64}',args.expected_freeze_sha256),'Explicit freeze approval required')
    return compare(args.expected_freeze_sha256)

if __name__=='__main__':
    sys.exit(main())
