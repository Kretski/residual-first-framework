#!/usr/bin/env python3
"""D1-A historical-only waveform generation; no simulated observations or fits.
Versioned generation stage. Requires frozen local Git files and explicit CLI mode.
"""
from __future__ import annotations
import argparse, hashlib, json, math, os, shutil, signal, subprocess, sys, tempfile, time
from pathlib import Path
from datetime import datetime, timezone
import fcntl
sys.dont_write_bytecode = True
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np

VERSION = '1.0'
BASE = 'e68cd0d'
PREFIX = 'scanner/gw/validation/o4c_d1_engineering'
RUN = Path('/mnt/d/research/O4c_Independent_Validation/audit/D1A_generation_v1')
PLAN_SHA = '4f95a4dc23600a70472b59e0cdb4ee749bbf3ee4c475ad7483fc150d877f7ec0'
READY_SHA = 'c3d1c70ce367ef730746e4a0c603ec82476b8b971ab6994564f8a863c5e9690e'
PILOT_SHA = 'c6f16565e4778dfcda8204ada377ae53377b75eb85ba6e22d3760000b0e03960'
DEPS = {
 'd1a_readiness_v1.py':'702ccac4e548019da80cc39a056b48f19a89834edc3bb2c200e01d6066fd36b4',
 'd1_pool_plan_v1.py':'28f6153517dec90ba10cb82737cbab77198d8d8df127c498f5e67e7810cf735c',
 'd1_capacity_probe_v1.py':'b8416a560dc787a0f77604997f3fbc2f254f36dc8c548168b47911988757f6bc',
 'd1_capacity_nyquist_replay_v1.py':'1b0f1ec2e66f226069b7a4fb0dfca100ab992cf79d760b4a007737cec1adfd84',
 'd1_eob_convergence_v1.py':'441ff1b0c3b78f3344d22be761dcaa592bf77eeeeeebb579c43d2b6dc7fd0205',
 'd1a_scan_capacity_probe_v1.py':'e7c6ba77f6975b038c84fcb2870e2295a7c48f4927bfec503864a44ac89c446c',
}
POOLS = ('calibration_XPHM','calibration_EOB','check_XPHM','check_EOB')
FIRST, LAST, NEED = 8, 48, 20  # LAST exclusive
MAX_S, ATTEMPT_S = 36*3600., 180.
SCAN_CONDITIONAL_H = 12
MARGIN = 1.25
P90_FLOOR = {'XPHM':4.066, 'EOB':21.029}
MIB, GIB = 2**20, 2**30
MIN_FREE_KIB = 512*1024
TD_CAP = 16_777_216
DOC = 'D1A_GENERATION_PROTOCOL_v1.0.md'
MANIFEST = 'D1A_GENERATION_FREEZE_v1.sha256'
CONFIG = 'D1A_GENERATION_CONFIG_v1.json'


def require(ok, msg):
    if not ok: raise RuntimeError(msg)


def utc(): return datetime.now(timezone.utc).isoformat()

def sha_bytes(b): return hashlib.sha256(b).hexdigest()

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4<<20),b''): h.update(b)
    return h.hexdigest()

def canonical(x): return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()

def read(p): return json.loads(Path(p).read_bytes())

def atomic(p, data, *, new=False, array=False):
    p=Path(p); require(not p.is_symlink(),'symlink output')
    if new: require(not p.exists(),f'preserve existing file: {p.name}')
    p.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.tmp_',dir=p.parent)
    try:
        with os.fdopen(fd,'wb') as f:
            if array: np.save(f,data,allow_pickle=False)
            else: f.write(json.dumps(data,indent=2,allow_nan=False).encode()+b'\n')
            f.flush(); os.fsync(f.fileno())
        os.replace(tmp,p)
        dfd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY)
        try: os.fsync(dfd)
        finally: os.close(dfd)
    finally:
        if os.path.exists(tmp): os.unlink(tmp)


def git(repo,*args):
    return subprocess.check_output(['git','-C',str(repo),*args],stderr=subprocess.PIPE,timeout=180)


def support():
    here=Path(__file__).resolve().parent
    for n,h in DEPS.items(): require(sha(here/n)==h,f'support SHA mismatch: {n}')
    import d1a_scan_capacity_probe_v1 as sp
    import d1_capacity_nyquist_replay_v1 as retry
    import d1_eob_convergence_v1 as cv
    rd,q,pm=sp.support()
    for mod in (sp,retry,cv): require(Path(mod.__file__).resolve().parent==here,'unexpected support import')
    require(retry.load_base() is q,'probe import mismatch')
    return sp,retry,cv,rd,q,pm


def frozen_config():
    return {'version':VERSION,'stage':'historical_only_generation','candidate_start_inclusive':FIRST,
            'candidate_end_exclusive':LAST,'required_per_pool':NEED,'pool_order':list(POOLS),
            'event_order':'frozen search then confirm; ledger order','max_candidates':7040,
            'required_waveforms':3520,'active_runner_limit_seconds':MAX_S,
            'candidate_limit_seconds':ATTEMPT_S,'scan_budget_hours_conditional':SCAN_CONDITIONAL_H,
            'scan_count_conditional':91520,'retry_factors':[1,2,4],
            'forecast_margin':MARGIN,'prior_p90_seconds':P90_FLOOR,'forecast_min_completed_events':3,
            'td_max_samples':TD_CAP,'minimum_host_C_free_GiB':8,'minimum_run_free_GiB':3,
            'minimum_WSL_available_KiB':MIN_FREE_KIB,'worker_rss_fraction':0.8,
            'raw_strain_access':False,'o4c_access':False,'noise_simulations':False,
            'statistical_execution_authorized':False,
            'duplicate_policy':'reject exact raw complex64 bytes matching any known engineering waveform or previously retained pilot array (global); consume candidate',
            'resume_policy':'clean boundary pause only; no retry of recorded attempt; unclean termination blocks review'}


def verify_inputs(repo,root,pe,plan_path):
    sp,retry,cv,rd,q,pm=support()
    here=Path(__file__).resolve().parent
    require(here==(repo/PREFIX/'code').resolve(),'run committed code only')
    require(git(repo,'branch','--show-current').decode().strip()=='o4c-d1-engineering','wrong branch')
    require(not git(repo,'status','--porcelain').strip(),'repository not clean')
    git(repo,'merge-base','--is-ancestor',BASE,'HEAD')
    head=git(repo,'rev-parse','HEAD').decode().strip()
    paths=[f'code/{Path(__file__).name}',DOC,CONFIG,MANIFEST]+[f'code/{n}' for n in DEPS]
    for n in paths:
        p=repo/PREFIX/n
        require(p.read_bytes()==git(repo,'show',f'HEAD:{PREFIX}/{n}'),f'unfrozen bytes: {n}')
    expected=[sha(repo/PREFIX/n)+'  '+n for n in paths[:3]]
    require((repo/PREFIX/MANIFEST).read_text().splitlines()==expected,'freeze manifest mismatch')
    require(read(repo/PREFIX/CONFIG)==frozen_config(),'configuration mismatch')
    require(sha(plan_path)==PLAN_SHA,'candidate ledger SHA mismatch')
    require(sha(repo/PREFIX/'D1A_ENGINEERING_REVIEW_AND_PILOT_DRAFT_v0.3.md')==PILOT_SHA,'pilot draft mismatch')
    plan=read(plan_path); recs=q.get_records(plan,pm)
    old={}; hashes={}
    names=('ENGINEERING_RECORD.json','D1A_readiness_v1.json','D1_capacity_probe_v1.json',
           'D1_capacity_nyquist_replay_v1.json','D1_eob_convergence_v1.json',
           'D1_eob_phase_diagnostic_v1.json','D1A_scan_capacity_probe_v1.json')
    for n in names:
        data=git(repo,'show',f'{BASE}:{PREFIX}/audit/{n}')
        require(data==git(repo,'show',f'HEAD:{PREFIX}/audit/{n}'),f'engineering record changed: {n}')
        hashes[n]=sha_bytes(data); old[n]=json.loads(data)
    er=old[names[0]]; ready=old[names[1]]; scan=old[names[-1]]
    require(hashes[names[1]]==READY_SHA and er['readiness_report_sha256']==READY_SHA,'readiness SHA mismatch')
    for n,k in zip(names[2:6],('capacity_probe_sha256','replay_report_sha256','convergence_report_sha256','phase_report_sha256')):
        require(hashes[n]==er[k],f'engineering archive SHA mismatch: {n}')
    sm=git(repo,'show',f'{BASE}:{PREFIX}/audit/D1A_scan_capacity_probe_v1.sha256').decode().split()
    require(sm==[hashes[names[-1]],names[-1]],'scan report SHA mismatch')
    require(er['capacity']['status']=='D1A_CAPACITY_BLOCKED_24H' and
            er['original_eob_raw_convergence_verdict']=='FAIL_PRESERVED','historical verdict changed')
    require(ready['status']=='D1A_TIMING_AND_PREFIX_REPLAY_COMPLETE_REVIEW_REQUIRED' and not ready['blockers'], 'readiness blocked')
    require(scan['status']=='SCAN_PROBE_COMPLETE_CAPACITY_CRITERION_MET_REVIEW_REQUIRED' and not scan['blockers'] and
            scan['completed_scans']==528 and scan['summary']['bitwise_repeat_cells_passed']==176 and
            scan['summary']['planning_estimate_hours']<=SCAN_CONDITIONAL_H, 'scan capacity mismatch')
    for r in (ready,scan):
        require(r['scientific_execution_authorized'] is False and r['o4c_access'] is False and r['strain_access'] is False,'invalid authorization flags')
    require(scan['input_sha256']=={'plan':PLAN_SHA,'readiness':READY_SHA,'pilot':PILOT_SHA} and ready['input_sha256']['plan']==PLAN_SHA,'input lineage mismatch')
    historical=rd.verify_repo(repo,root,recs,pm)
    require(historical==scan['historical']==ready['historical_repo_provenance'],'historical lineage differs')
    known=verify_candidate_ledger(recs,ready,old)
    versions,errors=q.dependency_check()
    require(not errors and versions==ready['versions']==scan['versions'] and not q.version_differences(recs,root,pm,versions),'dependency mismatch')
    require(retry.factors('D1_NYQUIST_FACTOR=1\nD1_NYQUIST_FACTOR=2')==[1,2], 'retry parsing')
    patched_sha=sha_bytes(retry.patched_text(root).encode())
    f5=pm.safe_path(root,'f5/f5_results.csv'); f5_sha=sha(f5)
    geometry={}; total=0
    for k,(ev,(coh,rec)) in enumerate(recs.items(),1):
        print(f'[preflight hashes {k}/44] {ev}',file=sys.stderr,flush=True)
        stem,m=q.verified_metadata(root,rec,pm)
        require(m['f5_sha256']==f5_sha,'historical f5 differs')
        require(sha(pm.safe_path(root,'cache_module2/'+stem+'_D.json'))==rec['v2_D_meta_sha256'],'D metadata mismatch')
        # Verify exact bytes before first candidate; recheck on event load.
        pe_path=pm.safe_path(pe,rec['pe_file']); base=pm.safe_path(root,'cache_module1/'+stem+'.npz')
        require(sha(pe_path)==rec['pe_sha256'] and sha(base)==rec['basis_npz_sha256'],f'PE/basis input SHA mismatch: {ev}')
        with np.load(base,allow_pickle=False) as z:
            fb=z['fb']; require(fb.ndim==1 and len(fb)>1 and np.isfinite(fb).all(),'invalid fb')
            shape=[len(m['ifos']),len(fb)]; freq=digest(np.asarray(fb,dtype='<f8'))
        geometry[ev]={'shape':shape,'ifos':m['ifos'],'frequency_sha256':freq,'cohort':coh,'label':rec['label'],
                      'pe_file':rec['pe_file'],'pe_sha256':rec['pe_sha256'],'basis_meta_sha256':rec['basis_meta_sha256'],
                      'basis_npz_sha256':rec['basis_npz_sha256'],'D_meta_sha256':rec['v2_D_meta_sha256']}
        total+=math.prod(shape)*8*NEED*4
    lineage={'code_sha256':sha(Path(__file__)),'protocol_sha256':sha(repo/PREFIX/DOC),
             'config_sha256':sha(repo/PREFIX/CONFIG),'freeze_manifest_sha256':sha(repo/PREFIX/MANIFEST),
             'freeze_commit':head,'parent_engineering_commit':git(repo,'rev-parse',BASE).decode().strip(),
             'plan_sha256':PLAN_SHA,'pilot_draft_sha256':PILOT_SHA,'engineering_sha256':hashes,
             'historical':historical,'versions':versions,'support_sha256':DEPS,'patched_source_sha256':patched_sha,
             'f5_sha256':f5_sha,'geometry':geometry,'known_engineering_waveform_hashes':len(known),
             'known_engineering_hash_set_sha256':sha_bytes(canonical(sorted(known))),
             'estimated_payload_bytes':total,'prior_generation_estimate_hours':er['capacity']['generation_planning_estimate_hours'],
             'scan_estimate_hours_conditional':scan['summary']['planning_estimate_hours']}
    require(lineage['prior_generation_estimate_hours']<=36,'generation planning capacity blocked')
    return lineage,recs,known,(sp,retry,cv,rd,q,pm)


def digest(a): return sha_bytes(np.ascontiguousarray(a).tobytes())


def verify_candidate_ledger(recs,ready,old):
    prefixes={a['event']:a for a in ready['events']}
    require(len(prefixes)==44 and set(prefixes)==set(recs),'prefix event mismatch')
    for ev,(_,r) in recs.items():
        a=prefixes[ev]; p=a['historical_prefix']
        require(a['candidate_ledger_reconstructed'] and a['D_prefix_verified'] and a['exact_candidate_ids_disjoint'],'readiness candidate proof missing')
        require(p['bounded_reconstruction_pass'] and p['returned_count']==32 and p['candidate_overlap_rows']==p['candidate_overlap_exact_parameters']==0,'prefix replay overlap')
        oldrows={v['row'] for v in p['attempts']}|{r['reference_row']}
        oldhashes={v['parameter_sha256'] for v in p['attempts'] if v['returned']}
        for pool in POOLS:
            require(len(r['pools'][pool])>=LAST,'pool too short')
            for v in r['pools'][pool]:
                require(v['row'] not in oldrows and v['parameter_sha256'] not in oldhashes and
                        v['permutation_position']>=r['excluded_prefix_end_exclusive'],'candidate overlaps known historical prefix')
    known=set(); checked=0
    for n,k in (('D1_capacity_probe_v1.json','attempts'),('D1_capacity_nyquist_replay_v1.json','attempts'),
                ('D1_eob_convergence_v1.json','pairs'),('D1_eob_phase_diagnostic_v1.json','pair_selection'),
                ('D1A_scan_capacity_probe_v1.json','visits')):
        for a in old[n][k]:
            i=a.get('candidate',a.get('candidate_index'))
            require(type(i) is int and 0<=i<FIRST,'engineering candidate in pilot')
            row=recs[a['event']][1]['pools'][a['pool']][i]
            require(row['row']==a.get('row',a.get('candidate_row')),'engineering row mismatch')
            if 'parameter_sha256' in a: require(row['parameter_sha256']==a['parameter_sha256'],'engineering fingerprint mismatch')
            for h in [a.get('waveform_sha256'),a.get('projected_waveform_sha256'),
                      *a.get('expected_waveform_sha256',[]),*[g.get('sha256') for g in a.get('generations',[])]]:
                if h: known.add(h)
            checked+=1
    require(checked==181,'engineering audit count mismatch')
    return known


def family(pool): return pool.rsplit('_',1)[1]

def spaces(sp,run,payload):
    free={str(p):shutil.disk_usage(p).free for p in (Path('/mnt/c'),Path('/mnt/d'),Path('/tmp'))}
    require(free['/mnt/c']>=8*GIB,'host C space below 8 GiB')
    require(free['/mnt/d']>=max(3*GIB,2*payload+GIB),'host D space below conservative reserve')
    require(free['/tmp']>=2*GIB,'WSL temporary space below 2 GiB')
    m=sp.meminfo(); require(m['MemAvailable_KiB']>=MIN_FREE_KIB,'WSL memory low')
    return {'free_bytes':free,'memory':m,'rss_limit_KiB':int(.8*min(m['MemAvailable_KiB'],m['MemTotal_KiB']))}


def attempt_paths(run,ev,pool,i):
    stem=f'{ev}/{pool}/{i:03d}'
    return run/'attempts'/f'{stem}.json',run/'arrays'/f'{stem}.npy'


def array_valid(a,shape): return a.dtype==np.dtype('<c8') and list(a.shape)==shape and np.isfinite(a).all() and np.any(a!=0)


def verify_attempts(run,recs,known,geometry,context_required=True):
    """Replay journal in fixed order; verify every saved array, no generation."""
    seen=set(known); records=[]; cells=[]; paths=set(); arrays=set(); gap=False
    for ev,(_,r) in recs.items():
        for pool in POOLS:
            accepted=0; attempted=0
            for i in range(FIRST,LAST):
                jp,ap=attempt_paths(run,ev,pool,i)
                if not jp.exists():
                    if accepted<NEED: gap=True
                    require(not ap.exists(),'orphan array')
                    continue
                require(not gap and accepted<NEED,'journal not a contiguous fixed-order prefix')
                a=read(jp); c=r['pools'][pool][i]
                require((a['event'],a['pool'],a['candidate'])==(ev,pool,i),'journal candidate mismatch')
                require(all(a[k]==c[k] for k in ('row','permutation_position','parameter_sha256')),'journal identity mismatch')
                require(a['status'] in ('ACCEPTED','REJECTED'),'incomplete attempt journal')
                if context_required:
                    require(a['actual_model']==('IMRPhenomXPHM' if family(pool)=='XPHM' else 'SEOBNRv5PHM'),'wrong realized model')
                    require(a['retry_factors'] in ([],[1],[1,2],[1,2,4]),'wrong retry sequence')
                    require(family(pool)=='EOB' or not a['retry_factors'],'XPHM has EOB retry factors')
                    if a['status']=='ACCEPTED': require(a['reason'] is None and (family(pool)!='EOB' or a['retry_factors']),'invalid accepted record')
                if context_required:
                    cp=run/'contexts'/f'{ev}.json'
                    require(cp.is_file() and a['context_sha256']==sha(cp),'context SHA mismatch')
                require(math.isfinite(a['seconds']) and a['seconds']>=0,'invalid duration')
                paths.add(jp.relative_to(run).as_posix()); attempted+=1
                if a['status']=='ACCEPTED':
                    require(ap.is_file() and sha(ap)==a['array_file_sha256'],'array file SHA mismatch')
                    x=np.load(ap,allow_pickle=False)
                    require(array_valid(x,geometry[ev]['shape']),'invalid stored array')
                    fp=digest(x); require(fp==a['waveform_sha256'] and fp not in seen,'realized waveform overlap')
                    seen.add(fp); accepted+=1; arrays.add(ap.relative_to(run).as_posix())
                else:
                    require(not ap.exists(),'rejected candidate has array')
                    require(bool(a['reason']),'rejection reason missing')
                    if context_required and a['reason']=='DUPLICATE_REALIZED_WAVEFORM': require(a['waveform_sha256'] in seen,'unsubstantiated duplicate rejection')
                records.append(a)
            cells.append({'event':ev,'pool':pool,'attempted':attempted,'accepted':accepted,'remaining_cap':0 if accepted==NEED else LAST-FIRST-attempted})
            if accepted<NEED: gap=True
    require(paths=={p.relative_to(run).as_posix() for p in (run/'attempts').rglob('*.json')},'unknown attempt path')
    require(arrays=={p.relative_to(run).as_posix() for p in (run/'arrays').rglob('*.npy')},'unknown array path')
    return records,cells,seen


def timing(rows,sp):
    out={}
    for fam in ('XPHM','EOB'):
        a=[r for r in rows if family(r['pool'])==fam]; vals=[r['seconds'] for r in a]
        ok=sum(r['status']=='ACCEPTED' for r in a)
        out[fam]={'attempted':len(a),'accepted':ok,'rejected':len(a)-ok,
                  'rejection_rate':None if not a else (len(a)-ok)/len(a),
                  **(sp.timing_stats(vals) if vals else {'median_s':None,'p95_s':None,'max_s':None,'sum_s':0})}
    return out


def forecast(rows,cells,contexts,elapsed,sp):
    tm=timing(rows,sp)
    pending={f:sum(c['remaining_cap'] for c in cells if family(c['pool'])==f) for f in P90_FLOOR}
    pending_events=len({c['event'] for c in cells if c['remaining_cap']})
    setups=[c['setup_seconds'] for c in contexts]
    sec=elapsed+MARGIN*(sum(pending[f]*max(P90_FLOOR[f],tm[f]['p95_s'] or 0.) for f in pending)
                        +pending_events*max(setups,default=0.))
    return {'active_runner_hours':elapsed/3600,'remaining_attempt_cap':pending,'pending_events':pending_events,
            'estimated_total_hours':sec/3600,'margin':MARGIN,'timing':tm}


def generate(root,rec,ctx,pool,row,deadline,limit,sp,retry,cv,q,pm):
    import residual_check as rc
    st,lab=ctx['st'],rec['label']; eob=family(pool)=='EOB'
    if eob:
        st,lab=q.eob_settings(st),q.EOB_LABEL
        require('deltaT' not in st['wf_args'] and st['wf_args'].get('approximant','SEOBNRv5PHM')=='SEOBNRv5PHM','EOB time step/model override')
        require(round(st['duration']*st['srate'])*4<=TD_CAP,'EOB TD size guard')
    require(pm.exact_fingerprints(ctx['tab'][row['row']:row['row']+1])[0]==row['parameter_sha256'],'candidate fingerprint changed')
    sample={k:float(ctx['tab'][row['row'],j]) for j,k in enumerate(pm.FIELDS)}
    env=dict(os.environ); env['PYTHONDONTWRITEBYTECODE']='1'
    peak=0; reason=None; arr=None
    with tempfile.TemporaryDirectory(prefix='d1a_gen_') as td:
        td=Path(td); job=td/'job.json'; out=td/'out.npz'; log=td/'stderr.log'
        job.write_text(json.dumps({'label':lab,'st':st,'samples':[sample]},allow_nan=False),encoding='utf-8')
        stop=min(deadline,time.monotonic()+ATTEMPT_S)
        with log.open('wb') as err:
            p=subprocess.Popen([sys.executable,str(Path(retry.__file__).resolve()),'--_worker',str(root),str(job),str(out)],
                 cwd=td,env=env,stdout=subprocess.DEVNULL,stderr=err,start_new_session=True)
            try:
                while p.poll() is None:
                    peak=max(peak,sp.rss_kib(p.pid))
                    if time.monotonic()>=stop: reason='TIMEOUT'; break
                    if peak>limit or sp.meminfo()['MemAvailable_KiB']<MIN_FREE_KIB: reason='MEMORY_GUARD'; break
                    time.sleep(.2)
            finally:
                if p.poll() is None:
                    try: os.killpg(p.pid,signal.SIGKILL)
                    except ProcessLookupError: pass
                p.wait()
        fac=retry.factors(log.read_text(errors='replace'))
        require(fac in ([],[1],[1,2],[1,2,4]),'unexpected Nyquist factor sequence')
        require(eob or not fac,'XPHM attempted EOB factor')
        if not reason:
            if p.returncode!=0 or not out.is_file(): reason=f'WORKER_EXIT_{p.returncode}'
            else:
                try:
                    with np.load(out,allow_pickle=False) as z:
                        if not bool(z['ok'][0]): reason='MODEL_ERROR:'+str(z['err'][0])[:200]
                        else:
                            arr=cv.projected(z['f'],z['hp'][0],z['hc'][0],ctx,sample,rc)
                            expected=q.project_fingerprint(z['f'],z['hp'][0],z['hc'][0],ctx,sample,rc)
                except Exception as exc: reason=f'OUTPUT_ERROR:{type(exc).__name__}:{str(exc)[:180]}'; arr=None
                if arr is not None:
                    require(not eob or fac,'missing EOB retry factor')
                    require(digest(arr)==expected,'projection implementations differ')
    return arr,reason,fac,peak


def load_event(root,pe,rec,q,pm,lineage):
    tick=time.monotonic(); ctx=q.load_context(root,pe,rec,pm)
    geom=lineage['geometry'][rec['event']]; require(list(ctx['ifos'])==geom['ifos'],'detector mismatch')
    require(digest(np.asarray(ctx['fb'],dtype='<f8'))==geom['frequency_sha256'],'frequency provenance mismatch')
    st_eob=q.eob_settings(ctx['st'])
    # The previously successful worker uses these same settings. If a config overrides
    # the approximant with its original XPHM string, block instead of silently substituting.
    require('deltaT' not in st_eob['wf_args'] and ('approximant' not in st_eob['wf_args'] or st_eob['wf_args']['approximant']=='SEOBNRv5PHM'),'EOB override guard')
    require(round(st_eob['duration']*st_eob['srate'])*4<=TD_CAP,'EOB TD size guard')
    provenance={'event':rec['event'],'label':rec['label'],'EOB_label':q.EOB_LABEL,
                'ifos':geom['ifos'],'shape':geom['shape'],'frequency_sha256':geom['frequency_sha256'],
                'XPHM_settings_sha256':sha_bytes(json.dumps(ctx['st'],allow_nan=False).encode()),'EOB_settings_sha256':sha_bytes(json.dumps(st_eob,allow_nan=False).encode()),
                'whitening_sha256':{i:digest(np.asarray(ctx['sw'][i],dtype='<f8')) for i in ctx['ifos']},
                'mean_calibration_sha256':{i:digest(np.asarray(ctx['calf'][i],dtype='<c16')) for i in ctx['ifos']},
                'projection_phase_reference_sha256':sha_bytes(np.asarray([ctx['seg_on']],dtype='<f8').tobytes()),
                'pe_sha256':rec['pe_sha256'],'basis_meta_sha256':rec['basis_meta_sha256'],
                'basis_npz_sha256':rec['basis_npz_sha256'],'D_meta_sha256':rec['v2_D_meta_sha256']}
    return ctx,provenance,time.monotonic()-tick


def acceptance(arr,reason,seen,shape):
    if arr is None:
        require(bool(reason),'invalid generation without reason')
        return 'REJECTED',reason,None
    require(reason is None and array_valid(arr,shape),'invalid successful generation')
    h=digest(arr)
    if h in seen: return 'REJECTED','DUPLICATE_REALIZED_WAVEFORM',h
    return 'ACCEPTED',None,h


def result_summary(rows,cells,sp):
    return {'events_completed':sum(all(c['accepted']==NEED for c in cells if c['event']==ev) for ev in {c['event'] for c in cells}),
            'pools_completed':sum(c['accepted']==NEED for c in cells),'pools_planned':len(cells),
            'attempted':len(rows),'accepted':sum(a['status']=='ACCEPTED' for a in rows),
            'rejected':sum(a['status']=='REJECTED' for a in rows),
            'duplicate_rejections':sum(a['reason']=='DUPLICATE_REALIZED_WAVEFORM' for a in rows),
            'family_timing':timing(rows,sp),
            'rejection_reasons':{r:sum(a['reason']==r for a in rows) for r in sorted({a['reason'] for a in rows if a['reason']})}}


def finalize(run,recs,known,lineage,sp):
    rows,cells,seen=verify_attempts(run,recs,known,lineage['geometry'])
    require(len(cells)==176 and all(c['accepted']==NEED for c in cells),'not all pools complete')
    accepted=[a for a in rows if a['status']=='ACCEPTED']
    require(len(accepted)==3520 and len(seen)-len(known)==3520 and len(rows)<=7040,'final count/hash mismatch')
    pool_sets={}
    for a in accepted: pool_sets.setdefault((a['event'],a['pool']),set()).add(a['waveform_sha256'])
    for ev in recs:
        require(all(len(pool_sets[ev,p])==NEED for p in POOLS),'cell identity count mismatch')
        require(len(set.union(*(pool_sets[ev,p] for p in POOLS)))==4*NEED,'cross-pool overlap')
    index=[]
    for a in rows:
        jp,ap=attempt_paths(run,a['event'],a['pool'],a['candidate'])
        r={'event':a['event'],'pool':a['pool'],'candidate':a['candidate'],'status':a['status'],
           'attempt_record':jp.relative_to(run).as_posix(),'attempt_record_sha256':sha(jp)}
        if a['status']=='ACCEPTED':
            r.update({'array':ap.relative_to(run).as_posix(),'array_file_sha256':a['array_file_sha256'],
                      'waveform_sha256':a['waveform_sha256'],'parameter_sha256':a['parameter_sha256'],
                      'row':a['row'],'actual_model':a['actual_model'],'retry_factors':a['retry_factors']})
        index.append(r)
    return {'status':'D1A_GENERATION_COMPLETE_REVIEW_REQUIRED','lineage':lineage,
            'summary':result_summary(rows,cells,sp),'cells':cells,'journal':index,
            'context_sha256':{ev:sha(run/'contexts'/f'{ev}.json') for ev in recs},
            'retained_exact_waveform_hash_disjointness_verified':True,'exact_overlap_count':0,
            'statistical_independence_established':False,'scientific_execution_authorized':False,
            'strain_access':False,'o4c_access':False,'noise_simulations':False,'scanning_executed':False}


def run_generation(run,lineage,recs,known,mods,resume,start):
    sp,retry,cv,rd,q,pm=mods
    root=Path.home()/'gw'; pe=Path.home()/'gwdata/pe'
    statepath=run/'state.json'
    if not resume: run.mkdir(exist_ok=False)
    require(run.is_dir() and not run.is_symlink(),'invalid run directory')
    with (run/'runner.lock').open('a+b') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if resume:
            state=read(statepath)
            require(state['status']=='D1A_GENERATION_PAUSED' and state['active_attempt'] is None,'only a clean paused run can resume')
            require(state['lineage']==lineage and state['run_id']==sha_bytes(canonical(lineage)),'resume lineage differs')
            require(not (run/'PAUSE_REQUEST').exists(),'remove pause request before resume')
            require(not (run/'manifest.json').exists(),'final manifest exists')
            prior=float(state['active_runner_seconds'])
        else:
            prior=0.
            state={'status':'D1A_GENERATION_INITIALIZED','run_id':sha_bytes(canonical(lineage)),
                   'lineage':lineage,'started_utc':utc(),'active_runner_seconds':0.,'active_attempt':None,
                   'sessions':[],'blockers':[],'attempted':0,'accepted':0,
                   'generation_only_invocation':True,'scientific_execution_authorized':False,'statistical_independence_established':False,
                   'strain_access':False,'o4c_access':False,'noise_simulations':False,'scanning_executed':False}
            atomic(statepath,state,new=True)
        require(math.isfinite(prior) and 0<=prior<MAX_S,'invalid remaining budget')
        elapsed=lambda:prior+time.monotonic()-start
        deadline=start+MAX_S-prior
        rows,cells,seen=verify_attempts(run,recs,known,lineage['geometry'])
        require(len(rows)==state['attempted'] and sum(c['accepted'] for c in cells)==state['accepted'],'checkpoint counts mismatch')
        table={(c['event'],c['pool']):c for c in cells}
        setups=[]
        for p in sorted((run/'contexts').glob('*.json')):
            c=read(p); require(c['event'] in recs and p.stem==c['event'],'unknown context')
            setups.append(c)
        require(not any(c['remaining_cap']==0 and c['accepted']<NEED for c in cells),'exhausted pool')
        resources=spaces(sp,run,lineage['estimated_payload_bytes'])
        state['sessions'].append({'started_utc':utc(),'initial_resources':resources,'prior_active_runner_seconds':prior})
        state['status']='D1A_GENERATION_IN_PROGRESS'; state['active_runner_seconds']=elapsed(); atomic(statepath,state)
        try:
            sys.path.insert(0,str(root))
            import module1_run as historical_run
            import residual_check as rc
            require(historical_run.code_hash()[0]==pm.V1 and rc.read_strain is historical_run._forbidden and rc.segment is historical_run._forbidden,'historical strain guard mismatch')
            for rank,(ev,(_,rec)) in enumerate(recs.items(),1):
                if all(table[ev,p]['accepted']==NEED for p in POOLS): continue
                if (run/'PAUSE_REQUEST').exists(): state['status']='D1A_GENERATION_PAUSED'; break
                require(elapsed()<MAX_S,'36-hour active runner budget exhausted')
                spaces(sp,run,lineage['estimated_payload_bytes'])
                ctx,provenance,setup_s=load_event(root,pe,rec,q,pm,lineage)
                cp=run/'contexts'/f'{ev}.json'
                if cp.exists():
                    existing=read(cp); require({k:v for k,v in existing.items() if k!='setup_seconds'}==provenance,'event context changed on resume')
                else:
                    existing={**provenance,'setup_seconds':setup_s}; atomic(cp,existing,new=True); setups.append(existing)
                csha=sha(cp)
                print(f'[{rank}/44] {ev} setup={setup_s:.2f}s',file=sys.stderr,flush=True)
                pause=False
                for pool in POOLS:
                    cell=table[ev,pool]
                    while cell['accepted']<NEED:
                        if (run/'PAUSE_REQUEST').exists(): pause=True; break
                        require(elapsed()<MAX_S,'36-hour active runner budget exhausted')
                        require(cell['attempted']<LAST-FIRST,'pool exhausted below 20 accepted waveforms')
                        i=FIRST+cell['attempted']; row=rec['pools'][pool][i]
                        jp,ap=attempt_paths(run,ev,pool,i)
                        require(not jp.exists() and not ap.exists(),'attempt path already exists')
                        state['active_attempt']={'event':ev,'pool':pool,'candidate':i}; state['active_runner_seconds']=elapsed(); atomic(statepath,state)
                        tick=time.monotonic()
                        arr,reason,fac,peak=generate(root,rec,ctx,pool,row,deadline,resources['rss_limit_KiB'],sp,retry,cv,q,pm)
                        status,reason,h=acceptance(arr,reason,seen,lineage['geometry'][ev]['shape'])
                        a={'event':ev,'pool':pool,'candidate':i,**row,'status':status,'reason':reason,
                           'actual_model':'IMRPhenomXPHM' if family(pool)=='XPHM' else 'SEOBNRv5PHM',
                           'context_sha256':csha,'retry_factors':fac,'worker_peak_RSS_sampled_KiB':peak,
                           'waveform_sha256':h,'array_file_sha256':None}
                        if status=='ACCEPTED':
                            atomic(ap,arr,new=True,array=True); a['array_file_sha256']=sha(ap)
                            seen.add(h); cell['accepted']+=1
                        a['seconds']=time.monotonic()-tick
                        atomic(jp,a,new=True); del arr
                        rows.append(a); cell['attempted']+=1
                        cell['remaining_cap']=0 if cell['accepted']==NEED else LAST-FIRST-cell['attempted']
                        state['attempted']=len(rows); state['accepted']+=int(status=='ACCEPTED'); state['active_attempt']=None
                        state['active_runner_seconds']=elapsed(); atomic(statepath,state)
                        print(f'  {pool} idx={i:02} {status} {cell["accepted"]}/{NEED}; {a["seconds"]:.2f}s; total={state["accepted"]}/3520',file=sys.stderr,flush=True)
                        if reason=='MEMORY_GUARD': raise RuntimeError('native worker memory guard')
                        require(elapsed()<MAX_S,'36-hour active runner budget exhausted')
                    if pause: break
                    require(cell['accepted']==NEED,'pool incomplete')
                del ctx
                if pause: state['status']='D1A_GENERATION_PAUSED'; break
                f=forecast(rows,cells,setups,elapsed(),sp)
                state.setdefault('event_forecasts',[]).append({'after_event':ev,**f}); atomic(statepath,state)
                print(json.dumps({'event_complete':ev,**f},allow_nan=False),flush=True)
                done=sum(all(table[x,p]['accepted']==NEED for p in POOLS) for x in recs)
                if done>=3 and f['pending_events'] and f['estimated_total_hours']>36:
                    raise RuntimeError('D1A_CAPACITY_FORECAST_EXCEEDS_36H')
            else:
                final=finalize(run,recs,known,lineage,sp)
                require(elapsed()<MAX_S,'36-hour active runner budget exceeded during final verification')
                final['run_id']=state['run_id']; final['active_runner_seconds']=elapsed()
                atomic(run/'manifest.json',final,new=True)
                state['manifest_sha256']=sha(run/'manifest.json')
                require(elapsed()<MAX_S,'36-hour budget exceeded writing manifest')
                state['status']=final['status']
        except KeyboardInterrupt:
            state['status']='D1A_GENERATION_BLOCKED_INTERRUPTED'; state['blockers'].append('unclean interrupt; no replay of ambiguous attempt')
        except Exception as exc:
            state['status']='D1A_GENERATION_BLOCKED'; state['blockers'].append(f'{type(exc).__name__}: {exc}')
        finally:
            state['active_runner_seconds']=elapsed(); state['updated_utc']=utc()
            state['summary']=result_summary(rows,cells,sp)
            atomic(statepath,state)
    print(json.dumps({k:state.get(k) for k in ('status','run_id','active_runner_seconds','attempted','accepted','summary','blockers','manifest_sha256')},indent=2,allow_nan=False))
    return 0 if state['status'] in ('D1A_GENERATION_PAUSED','D1A_GENERATION_COMPLETE_REVIEW_REQUIRED') else 2


def self_test():
    global LAST,NEED
    old=(LAST,NEED); LAST=11; NEED=2
    try:
        with tempfile.TemporaryDirectory() as td:
            run=Path(td); ev='toy'; pool=POOLS[0]
            r={'pools':{p:[{'row':j+100*k,'permutation_position':j+100*k,'parameter_sha256':str(j+100*k)} for j in range(11)] for k,p in enumerate(POOLS)}}
            recs={ev:('search',r)}; geom={ev:{'shape':[1,2]}}; known=set()
            assert verify_attempts(run,recs,known,geom,False)[0]==[]
            a=np.array([[1+1j,2+1j]],dtype='<c8'); b=a*2
            def fake(i,status,x=None,reason=None):
                jp,ap=attempt_paths(run,ev,pool,i)
                z={'event':ev,'pool':pool,'candidate':i,**r['pools'][pool][i],'status':status,'seconds':1.,'reason':reason,
                   'waveform_sha256':None,'array_file_sha256':None}
                if x is not None:
                    atomic(ap,x,new=True,array=True); z.update(waveform_sha256=digest(x),array_file_sha256=sha(ap))
                atomic(jp,z,new=True)
            assert acceptance(a,None,known,[1,2])[0]=='ACCEPTED'
            fake(8,'ACCEPTED',a)
            rr,cc,seen=verify_attempts(run,recs,known,geom,False)
            assert len(rr)==1 and cc[0]['accepted']==1 and acceptance(a,None,seen,[1,2])[1]=='DUPLICATE_REALIZED_WAVEFORM'
            fake(9,'REJECTED',reason='DUPLICATE_REALIZED_WAVEFORM'); fake(10,'ACCEPTED',b)
            rr,cc,seen=verify_attempts(run,recs,known,geom,False)
            assert len(rr)==3 and cc[0]['accepted']==2 and cc[0]['remaining_cap']==0
            jp,ap=attempt_paths(run,ev,pool,10)
            raw=ap.read_bytes(); ap.write_bytes(raw+b'x')
            try: verify_attempts(run,recs,known,geom,False); raise AssertionError('corruption accepted')
            except RuntimeError as e: assert 'SHA mismatch' in str(e)
            ap.write_bytes(raw)
            try: verify_attempts(run,recs,{digest(a)},geom,False); raise AssertionError('known duplicate accepted')
            except RuntimeError as e: assert 'overlap' in str(e)
            orphan=attempt_paths(run,ev,POOLS[1],8)[1]; atomic(orphan,a,new=True,array=True)
            try: verify_attempts(run,recs,known,geom,False); raise AssertionError('orphan accepted')
            except RuntimeError as e: assert 'orphan' in str(e)
    finally: LAST,NEED=old
    assert 44*len(POOLS)*(LAST-FIRST)==7040 and 44*len(POOLS)*NEED==3520
    assert frozen_config()['statistical_execution_authorized'] is False
    class ToyStats:
        @staticmethod
        def timing_stats(v):
            return {'count':len(v),'median_s':float(np.median(v)),'p95_s':max(v),'max_s':max(v),'sum_s':sum(v)}
    cells=[{'event':str(e),'pool':p,'remaining_cap':40} for e in range(44) for p in POOLS]
    f=forecast([],cells,[],0,ToyStats())
    assert f['remaining_attempt_cap']=={'XPHM':3520,'EOB':3520}
    assert abs(f['estimated_total_hours']-30.671666666666667)<1e-10
    assert forecast([{'pool':'check_EOB','seconds':90.,'status':'REJECTED'}],cells,[],1,ToyStats())['estimated_total_hours']>36
    synthetic_runner_test()
    print('SYNTHETIC GENERATION JOURNAL, DUPLICATE, HASH, FORECAST AND PAUSE/RESUME SELF-TEST: PASS')
    return 0



def synthetic_runner_test():
    # Exercise the actual runner's boundary-pause/resume state machine with fake
    # generation and fake metadata. Never import waveform libraries or read PE.
    from types import SimpleNamespace
    from unittest.mock import patch
    import contextlib, io
    global LAST, NEED
    old=(LAST,NEED); LAST=11; NEED=2
    try:
        with tempfile.TemporaryDirectory() as td:
            run=Path(td)/'run'; ev='toy'; calls=[]
            r={'pools':{p:[{'row':j+100*k,'permutation_position':j+100*k,'parameter_sha256':str(j+100*k)} for j in range(11)] for k,p in enumerate(POOLS)}}
            recs={ev:('search',r)}; lin={'geometry':{ev:{'shape':[1,2]}},'estimated_payload_bytes':64}
            pm=SimpleNamespace(V1='toy'); fn=lambda:None
            fake_mods={'module1_run':SimpleNamespace(code_hash=lambda:('toy',{}),_forbidden=fn),
                       'residual_check':SimpleNamespace(read_strain=fn,segment=fn)}
            sp=SimpleNamespace(timing_stats=lambda v:{'count':len(v),'median_s':float(np.median(v)), 'p95_s':max(v),'max_s':max(v),'sum_s':sum(v)})
            mods=(sp,None,None,None,None,pm)
            def fake_generate(root,rec,ctx,pool,row,*_):
                k=row['row']; require(k not in calls,'re-generated completed candidate'); calls.append(k)
                if len(calls)==2: (run/'PAUSE_REQUEST').touch()
                return np.array([[k+1j,k+2j]],dtype='<c8'),None,([1] if family(pool)=='EOB' else []),1
            def fake_finalize(run,recs,known,lineage,sp):
                rows,cells,seen=verify_attempts(run,recs,known,lineage['geometry'])
                assert len(rows)==len(seen)==8 and all(c['accepted']==2 for c in cells)
                return {'status':'D1A_GENERATION_COMPLETE_REVIEW_REQUIRED','summary':result_summary(rows,cells,sp)}
            with patch.dict(sys.modules,fake_mods), patch.multiple(sys.modules[__name__],
                  generate=fake_generate,spaces=lambda *a:{'rss_limit_KiB':100000},
                  load_event=lambda *a:({}, {'event':ev}, .01),finalize=fake_finalize), contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):
                assert run_generation(run,lin,recs,set(),mods,False,time.monotonic())==0
                st=read(run/'state.json'); assert st['status']=='D1A_GENERATION_PAUSED' and st['accepted']==2 and len(calls)==2
                prior=st['active_runner_seconds']; (run/'PAUSE_REQUEST').unlink()
                assert run_generation(run,lin,recs,set(),mods,True,time.monotonic())==0
                st=read(run/'state.json'); assert st['status']=='D1A_GENERATION_COMPLETE_REVIEW_REQUIRED' and st['accepted']==8 and len(calls)==8
                assert st['active_runner_seconds']>=prior and len(st['sessions'])==2
                assert sha(run/'manifest.json')==st['manifest_sha256']
    finally: LAST,NEED=old


def main():
    tick=time.monotonic()
    ap=argparse.ArgumentParser(description=__doc__)
    modes=ap.add_mutually_exclusive_group(required=True)
    for flag in ('self-test','precheck','authorize-generation-only','resume-generation-only','verify-existing'): modes.add_argument('--'+flag,action='store_true')
    ap.add_argument('--repo',type=Path); ap.add_argument('--plan',type=Path)
    args=ap.parse_args()
    if args.self_test: return self_test()
    require(args.repo and args.plan,'repo and plan required')
    repo=args.repo.resolve(strict=True); root=(Path.home()/'gw').resolve(strict=True); pe=(Path.home()/'gwdata/pe').resolve(strict=True)
    require(not RUN.is_symlink() and RUN.parent.resolve(strict=True)==RUN.parent and not RUN.is_relative_to(repo),'unexpected output root')
    lineage,recs,known,mods=verify_inputs(repo,root,pe,args.plan.resolve(strict=True))
    sp=mods[0]
    if args.verify_existing:
        state=read(RUN/'state.json')
        require(state['status']=='D1A_GENERATION_COMPLETE_REVIEW_REQUIRED' and state['active_attempt'] is None and not state['blockers'],'run not complete')
        require(state['lineage']==lineage and state['active_runner_seconds']<=MAX_S,'completed run lineage/budget mismatch')
        mp=RUN/'manifest.json'
        require(sha(mp)==state['manifest_sha256'],'manifest SHA mismatch')
        manifest=read(mp)
        reconstructed=finalize(RUN,recs,known,lineage,sp)
        require({k:v for k,v in manifest.items() if k not in ('run_id','active_runner_seconds')}==reconstructed,'manifest does not reproduce')
        require(manifest['run_id']==state['run_id'] and manifest['active_runner_seconds']<=MAX_S,'manifest lineage/budget mismatch')
        print(json.dumps({'status':'D1A_GENERATION_MANIFEST_REVERIFIED','manifest_sha256':sha(mp),'summary':manifest['summary'],'exact_overlap_count':0,'scientific_execution_authorized':False},indent=2))
        return 0
    resources=spaces(sp,RUN,lineage['estimated_payload_bytes'])
    if args.precheck:
        require(not RUN.exists(),'existing run must be preserved; use resume only if clean paused')
        # Verify checkpoint durability on the actual volume, then delete only the test directory.
        with tempfile.TemporaryDirectory(prefix='.d1a_checkpoint_test_',dir=RUN.parent) as td:
            p=Path(td)/'test.json'; atomic(p,{'probe':1},new=True); atomic(p,{'probe':2}); require(read(p)=={'probe':2},'atomic checkpoint test failed')
            with (Path(td)/'test.lock').open('a+b') as lock: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        print(json.dumps({'status':'D1A_GENERATION_PREFLIGHT_PASS_NOT_RUN','lineage':lineage,
                          'candidate_pools':176,'candidate_cap':7040,'required_waveforms':3520,
                          'engineering_records_checked':181,'generation_budget_hours':36,
                          'scan_budget_hours_conditional':12,'resources':resources,
                          'output_root':str(RUN),'scientific_execution_authorized':False,'o4c_access':False},indent=2,allow_nan=False))
        return 0
    return run_generation(RUN,lineage,recs,known,mods,args.resume_generation_only,tick)


if __name__=='__main__': sys.exit(main())
