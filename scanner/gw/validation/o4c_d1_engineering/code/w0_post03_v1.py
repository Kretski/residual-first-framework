#!/usr/bin/env python3
"""W0 diagnostic 03. Historical fixed-reference model disagreement only."""
from __future__ import annotations
import argparse, gc, hashlib, json, math, os, shutil, signal, subprocess, sys
import tempfile, time
from pathlib import Path
sys.dont_write_bytecode=True
os.environ['PYTHONDONTWRITEBYTECODE']='1'
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np

PREFIX='scanner/gw/validation/o4c_d1_engineering'
BASE='19a78b8'
TAG='a6486bd4fc2047224cf193773a021ee8cb005ba1'
GEN_CODE='b693a57e02acc1b72a2ded557d0a22769493a96a5cb796331ac5d9b27e2620a1'
GEN_COMMIT='edf916ef292db7e6eedb71cafa1a458a66a1ff2e'
GEN_MAN='a8cc78dbfb1b6161b4685bdf33414dfd1c8a0bba17724c6e63383c900bfdb647'
PARENT_STATE='1231f7c2677afe54fbb960bc1810c075740908d0ded7ad2b83621b261b988d06'
PILOT_REPORT='72ee156f1096a96670ea80045c1a87286ab03b8cd19868b1a1812cf6902cff45'
REC_CODE='36c0f4f4f0e7f6f338129902897a9c73cd35829d718c40304dd846dd670122ec'
POST02='8d93efd342769384f9666675596638ec5c95f5ab09e36520c172c882e95aedb6'
PROTO_SHA='c417e0146a341c4f34f9a98f63440716e6f462692685497edb700cfecb82c8e3'
PLAN_SHA='4f95a4dc23600a70472b59e0cdb4ee749bbf3ee4c475ad7483fc150d877f7ec0'
AUDIT=Path('/mnt/d/research/O4c_Independent_Validation/audit')
PLAN=AUDIT/'D1A_readiness_freeze_v1/D1_pool_plan_v1.json'
GEN=AUDIT/'D1A_generation_v1'
OUT=AUDIT/'W0_POST03_v1'
DOC='W0_WAVEFORM_DISCRIMINATION_PROTOCOL_v0.2_DRAFT.md'
SUP='W0_POST03_IMPLEMENTATION_v1.0.md'
CFG='W0_POST03_CONFIG_v1.json'
FREEZE='W0_POST03_FREEZE_v1.sha256'
FILES=['code/w0_post03_v1.py',DOC,SUP,CFG]
COUNTS={'search':24,'confirm':20}
FAMILY={'XPHM':'IMRPhenomXPHM','EOB':'SEOBNRv5PHM'}
# Proposed operational numerical tolerances. Frozen in CONFIG.
REF_RTOL=1e-6
A_SIGMA_RTOL=1e-4
GLS_RTOL=1e-8
QR_RTOL=1e-8
PHASE_MAX=.1
TIME_MAX=.1-5e-5
G_BUDGET=21600.
B_BUDGET=7200.
G_JOB=180.
B_JOB=120.
GIB=2**30
MIN_KIB=512*1024

def req(cond,msg):
    if not cond: raise RuntimeError(msg)

def sb(x): return hashlib.sha256(x).hexdigest()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for x in iter(lambda:f.read(4<<20),b''): h.update(x)
    return h.hexdigest()
def dig(a): return sb(np.ascontiguousarray(a).tobytes())
def read(p): return json.loads(Path(p).read_bytes())
def canonical(x): return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
def emit(x): print(json.dumps(x,indent=2,allow_nan=False),flush=True)
def write_new(p,x,array=False):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    req(not p.is_symlink(),'symlink output')
    with p.open('xb') as f:
        if array: np.save(f,x,allow_pickle=False)
        else: f.write(json.dumps(x,indent=2,allow_nan=False).encode()+b'\n')
        f.flush(); os.fsync(f.fileno())
    fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY)
    try: os.fsync(fd)
    finally: os.close(fd)

def filehash(p,h):
    p=Path(p)
    req(p.is_file() and p.resolve(strict=True)==p and not p.is_symlink() and sha(p)==h,'pinned file mismatch: '+str(p))
    return p

def blob(repo,ref,path):
    return subprocess.check_output(['git','-C',str(repo),'show',f'{ref}:{path}'],stderr=subprocess.PIPE,timeout=180)

def git(repo,*args):
    return subprocess.check_output(['git','-C',str(repo),*args],stderr=subprocess.PIPE,timeout=180)

def config():
    return {'version':'1.0','diagnostic':3,'historical_events':44,'cohorts':COUNTS,
     'reference':'first_argmax_historical_XPHM_log_likelihood','reference_only':True,
     'additional_reference_archives':[],'generation_route':'full_fixed_reference_roster_if_incomplete_archive',
     'logical_jobs_max':88,'internal_model_calls_max':176,'families':FAMILY,'factors':[1,2,4],
     'generation_and_inventory_seconds':G_BUDGET,'generation_job_seconds':G_JOB,
     'projection_seconds':B_BUDGET,'projection_event_seconds':B_JOB,'td_max_samples':16777216,
     'reference_relative_L2_max':REF_RTOL,'historical_A_sigma_relative_max':A_SIGMA_RTOL,
     'GLS_relative_tolerance':GLS_RTOL,'QR_orthogonality_relative_max':QR_RTOL,
     'event_low_strict':.3,'event_large_inclusive':1.,'catalog_large_inclusive':1.,
     'low_counts':{'search':22,'confirm':18},'large_counts':{'search':12,'confirm':10},
     'phase_max_rad':PHASE_MAX,'time_boundary_inclusive_s':TIME_MAX,
     'minimum_C_free_GiB':8,'minimum_D_free_GiB':3,'minimum_tmp_free_GiB':2,
     'minimum_WSL_MemAvailable_KiB':MIN_KIB,'worker_tree_rss_fraction':.8,
     'separate_generation_and_projection_cli_authorizations':True,
     'strain_access':False,'o4c_access':False,'noise_simulations':False,
     'qualification_authorized':False,'repeat_attempts':False}

def support():
    p=Path(__file__).resolve().with_name('d1a_generation_v1.py')
    req(p.is_file() and sha(p)==GEN_CODE,'generation support hash mismatch')
    import d1a_generation_v1 as gen
    req(Path(gen.__file__).resolve()==p,'generation support import mismatch')
    return gen

def frozen(repo):
    base=repo/PREFIX
    req(Path(__file__).resolve()==base/'code/w0_post03_v1.py','run committed W0 code only')
    req(git(repo,'branch','--show-current').decode().strip()=='o4c-d1-engineering','wrong branch')
    req(not git(repo,'status','--porcelain').strip(),'repository dirty')
    git(repo,'merge-base','--is-ancestor',BASE,'HEAD')
    head=git(repo,'rev-parse','HEAD').decode().strip()
    req(git(repo,'rev-parse','v3.0-stopped-0-edge^{commit}').decode().strip()==TAG,'historical tag changed')
    req(not git(repo,'diff','--name-only',BASE,head,'--','.',f':(exclude){PREFIX}/**').strip(),'non-W0 history changed')
    # W0 freeze may add only its own five named files to the existing branch.
    changed=set(git(repo,'diff','--name-only',BASE,head).decode().splitlines())
    req(changed=={f'{PREFIX}/{x}' for x in FILES+[FREEZE]},'unexpected freeze diff from POST02')
    hashes={}
    for x in FILES+[FREEZE]:
        p=base/x
        req(p.read_bytes()==blob(repo,head,f'{PREFIX}/{x}'),'unfrozen bytes '+x)
        hashes[x]=sha(p)
    req(hashes[DOC]==PROTO_SHA,'protocol bytes differ')
    req((base/FREEZE).read_text().splitlines()==[hashes[x]+'  '+x for x in FILES],'freeze manifest mismatch')
    req(read(base/CFG)==config(),'config mismatch')
    return {'freeze_commit':head,'freeze_hashes':hashes,'config':config()}

def evidence(repo):
    req(AUDIT.resolve(strict=True)==AUDIT,'audit root unexpected')
    filehash(PLAN,PLAN_SHA)
    filehash(GEN/'manifest.json',GEN_MAN)
    filehash(AUDIT/'D1A_statistical_pilot_v1/state.json',PARENT_STATE)
    report=read(filehash(AUDIT/'D1A_statistical_pilot_v1_1_recovery/report.json',PILOT_REPORT))
    req(report['scans']==91520 and report['disposition']['decision']=='FURTHER_WORK_NO_D1B'
        and report['qualification_authorized'] is False and report['o4c_access'] is False
        and report['strain_access'] is False,'pilot verdict/flags changed')
    for co,edge in [('search',35),('confirm',40)]:
        req(report['disposition']['counts'][co]['J']['edge']==edge,'pilot counts changed')
    path=f'{PREFIX}/audit/D1A_POST02_belt_readback_v1/READBACK.json'
    req(sb(blob(repo,BASE,path))==POST02 and blob(repo,BASE,path)==blob(repo,'HEAD',path),'POST02 receipt mismatch')
    filehash(AUDIT/'D1A_POST02_belt_readback_v1/READBACK.json',POST02)
    recovery=f'{PREFIX}/code/d1a_statistical_pilot_v1_1_recovery.py'
    req(sb(blob(repo,BASE,recovery))==REC_CODE and blob(repo,BASE,recovery)==blob(repo,'HEAD',recovery),'recovery code changed')
    close=f'{PREFIX}/audit/D1A_HISTORICAL_PILOT_RESULT_v1.1.json'
    req(blob(repo,'afd8041',close)==blob(repo,'HEAD',close),'closure record changed')
    receiptp=f'{PREFIX}/audit/D1A_generation_record_v1.json'
    receipt=json.loads(blob(repo,'1e31339',receiptp))
    req(blob(repo,'1e31339',receiptp)==blob(repo,'HEAD',receiptp)
        and receipt['manifest_sha256']==GEN_MAN and receipt['freeze_commit']==GEN_COMMIT
        and receipt['status']=='D1A_GENERATION_VERIFIED','generation receipt mismatch')
    filehash(GEN/'state.json',receipt['state_sha256'])
    man=read(GEN/'manifest.json')
    req(man['run_id']==receipt['run_id'] and man['summary']['accepted']==3520
        and man['strain_access'] is False and man['o4c_access'] is False,'generation manifest mismatch')
    return report,man

def guard_resources(sp,payload,limit=None):
    vals={p:shutil.disk_usage(p).free for p in ('/mnt/c','/mnt/d','/tmp')}
    req(vals['/mnt/c']>=8*GIB and vals['/mnt/d']>=3*GIB+payload and vals['/tmp']>=2*GIB,'disk reserve guard')
    m=sp.meminfo()
    req(m['MemAvailable_KiB']>=MIN_KIB,'WSL memory guard')
    lim=int(.8*min(m['MemAvailable_KiB'],m['MemTotal_KiB'])) if limit is None else limit
    req(lim>0,'nonpositive RSS limit')
    return {'free_bytes':vals,'memory':m,'rss_limit_KiB':lim}

def common(repo):
    line=frozen(repo); report,man=evidence(repo); gen=support()
    root=Path.home()/'gw'; pe=Path.home()/'gwdata/pe'
    req(root.resolve(strict=True)==root and pe.resolve(strict=True)==pe,'unexpected historical roots')
    gl,recs,_,mods=gen.verify_inputs(repo,root,pe,PLAN)
    req({**gl,'freeze_commit':GEN_COMMIT}==man['lineage'],'original generation lineage differs')
    sp,retry,cv,rd,q,pm=mods
    req(len(recs)==44,'incorrect historical population')
    payload=sum(2*math.prod(v['shape'])*8 for v in gl['geometry'].values())
    rr=guard_resources(sp,2*payload)
    # Verify catalogue grids without recalibrating or reading q-profiles.
    grids={}
    for c,n in COUNTS.items():
        events=[ev for ev,(co,_) in recs.items() if co==c]
        sig=np.array([q.verified_metadata(root,recs[ev][1],pm)[1]['sigma_lin'] for ev in events])
        g=report['lineage']['grid'][c]
        req(len(events)==n and events==g['events'] and np.array_equal(sig,g['sigma_lin'])
            and np.isfinite(sig).all() and (sig>0).all(),'historical grid roster mismatch')
        smin=float(sig.min())
        req(np.array_equal(np.round(np.arange(-8.,8.+1e-9,.05),6)*smin,g['grid']),'historical grid values mismatch')
        grids[c]={'events':events,'s_min':smin,'grid_sha256':dig(np.asarray(g['grid'],dtype='<f8'))}
    historical_estimator_fixture(sp,root)
    line.update({'generation_manifest_sha256':GEN_MAN,'pilot_report_sha256':PILOT_REPORT,
        'post02_sha256':POST02,'parent_state_sha256':PARENT_STATE,'historical_geometry':gl['geometry'],
        'historical_source':gl['historical'],'versions':gl['versions'],'grid':grids,
        'patched_source_sha256':gl['patched_source_sha256'],'plan_sha256':PLAN_SHA,
        'payload_bytes':payload,'historical_roots':[str(root),str(pe)]})
    return line,gen,mods,recs,man,rr

def start_stage(name):
    # Exclusive durable marker: failed/interrupted stage cannot silently be repeated.
    req(OUT.parent.resolve(strict=True)==OUT.parent and not OUT.is_symlink(),'unexpected W0 root')
    p=OUT/f'{name}_START.json'
    write_new(p,{'stage':name,'start_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
                 'no_resume':True,'o4c_access':False,'qualification_authorized':False})

def context(line,gen,mods,rec,man):
    sp,retry,cv,rd,q,pm=mods
    root,pe=map(Path,line['historical_roots'])
    if str(root) not in sys.path: sys.path.insert(0,str(root))
    import residual_check as rc
    def forbidden(*args,**kwargs): raise RuntimeError('strain access forbidden in W0')
    rc.read_strain=rc.segment=forbidden
    ctx,prov,_=gen.load_event(root,pe,rec,q,pm,{'geometry':line['historical_geometry']})
    old=read(filehash(GEN/'contexts'/f"{rec['event']}.json",man['context_sha256'][rec['event']]))
    req({k:v for k,v in old.items() if k!='setup_seconds'}==prov,'historical context mismatch')
    row=rec['reference_row']
    fp=pm.exact_fingerprints(ctx['tab'][row:row+1])[0]
    req(bool(fp),'reference fingerprint missing')
    sample={k:float(ctx['tab'][row,j]) for j,k in enumerate(pm.FIELDS)}
    eob=q.eob_settings(ctx['st'])
    req(all(eob[k]==ctx['st'][k] for k in ('f_ref','srate','duration','f_wf','f_an','f_high')),'model settings/geometry differ')
    # Both original polarizations paths use the same physical conversion function.
    # No waveform call in W0a. Retain the exact shared parameter fingerprint.
    import f3_derivatives as f3
    phys1=f3.physical(sample,ctx['st']); phys2=f3.physical(sample,eob)
    val=lambda p:np.asarray([p[0],p[1],*p[2],p[3]],dtype='<f8')
    req(np.isfinite(val(phys1)).all() and np.array_equal(val(phys1),val(phys2)),'physical conversion mismatch')
    return ctx,prov,sample,{'reference_row':row,'parameter_sha256':fp,'physical_conversion_sha256':dig(val(phys1)),'context':prov}

def w0a(repo):
    req(not OUT.exists(),'existing W0 root preserved; no repeat')
    OUT.mkdir(exist_ok=False); start_stage('W0A')
    tick=time.monotonic()
    line,gen,mods,recs,man,rr=common(repo)
    sp=mods[0]; rows=[]; accepted=[j for j in man['journal'] if j['status']=='ACCEPTED']
    req(len(accepted)==3520 and set(j['event'] for j in accepted)==set(recs),'historical sample inventory mismatch')
    for k,(ev,(c,rec)) in enumerate(recs.items(),1):
        req(time.monotonic()-tick<G_BUDGET,'W0a budget')
        ctx,prov,_,r=context(line,gen,mods,rec,man)
        old=[j for j in accepted if j['event']==ev and j['parameter_sha256']==r['parameter_sha256']]
        req(not old,'frozen pool reference overlap conflicts with provenance')
        rows.append({'event':ev,'cohort':c,**r,'archived_reference_matches':0})
        del ctx; gc.collect()
        guard_resources(sp,2*line['payload_bytes'],rr['rss_limit_KiB'])
        print(f'[{k}/44] {ev} reference and context verified',file=sys.stderr,flush=True)
    req(time.monotonic()-tick<G_BUDGET,'W0a budget')
    result={'status':'W0A_REFERENCE_ROSTER_SEALED_W0G_REQUIRED','lineage':line,
      'rows':rows,'planned_pairs':44,'historical_pool_records_checked':3520,
      'additional_reference_archives':[],'certified_archived_pairs':0,'conditional_W0G_route_approved':True,
      'waveform_jobs_dispatched':0,'active_seconds':time.monotonic()-tick,
      'o4c_access':False,'strain_access':False,'qualification_authorized':False}
    write_new(OUT/'W0A_ROSTER.json',result)
    emit({'status':result['status'],'roster_sha256':sha(OUT/'W0A_ROSTER.json'),'planned_pairs':44,
          'certified_archived_pairs':0,'active_seconds':result['active_seconds'],'waveform_jobs_dispatched':0,
          'next':'W0G requires separate exact-hash launch authorization'})

def tree_rss(pid):
    # Sum direct resident sizes for the entire Linux process tree (conservative,
    # possibly counting shared pages more than once).
    todo=[pid]; seen=set(); total=0
    while todo:
        n=todo.pop()
        if n in seen: continue
        seen.add(n)
        try:
            p=Path(f'/proc/{n}')
            for t in (p/'task').iterdir():
                try: todo.extend(int(x) for x in (t/'children').read_text().split())
                except (FileNotFoundError,ProcessLookupError): pass
            for ln in (p/'status').read_text().splitlines():
                if ln.startswith('VmRSS:'): total+=int(ln.split()[1]); break
        except (FileNotFoundError,ProcessLookupError): continue
    return total

def guarded(cmd,log,deadline,sp,limit,payload):
    peak=0
    req(time.monotonic()<deadline,'worker deadline already exceeded')
    guard_resources(sp,payload,limit)
    with log.open('xb') as f:
        p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
        try:
            while p.poll() is None:
                peak=max(peak,tree_rss(p.pid))
                req(peak<=limit,'process-tree RSS guard')
                req(time.monotonic()<deadline,'worker deadline exceeded')
                guard_resources(sp,payload,limit)
                time.sleep(.2)
            req(p.returncode==0,f'worker nonzero exit {p.returncode}')
        finally:
            if p.poll() is None:
                try: os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError: pass
                p.wait()
    return peak

def model_error(err):
    t=err.lower()
    # Restrict ordinary failures to known model-domain/nyquist classes.
    return (t.startswith(('runtimeerror:','valueerror:')) and
        ('domain' in t or ('ringdown frequency' in t and 'nyquist' in t)))

def generate_one(line,mods,rec,ctx,sample,fam,jobdir,deadline,limit):
    sp,retry,cv,rd,q,pm=mods
    root=Path(line['historical_roots'][0])
    import residual_check as rc
    label=rec['label'] if fam=='XPHM' else q.EOB_LABEL
    st=ctx['st'] if fam=='XPHM' else q.eob_settings(ctx['st'])
    req(fam=='XPHM' or ('deltaT' not in st['wf_args'] and
        st['wf_args'].get('approximant','SEOBNRv5PHM')=='SEOBNRv5PHM'),'EOB time/model override')
    with tempfile.TemporaryDirectory(prefix='w0_g_') as td:
        tmp=Path(td); job=tmp/'job.json'; out=tmp/'out.npz'
        write_new(job,{'label':label,'st':st,'samples':[sample]})
        log=jobdir/'worker.log'
        peak=guarded([sys.executable,str(Path(retry.__file__).resolve()),'--_worker',str(root),str(job),str(out)],
             log,min(deadline,time.monotonic()+G_JOB),sp,limit,2*line['payload_bytes'])
        factors=retry.factors(log.read_text(errors='replace'))
        req(factors in ([],[1],[1,2],[1,2,4]) and
            ((fam=='XPHM' and not factors) or (fam=='EOB' and bool(factors))),'invalid model retry sequence')
        req(out.is_file() and out.stat().st_size>0,'missing model output')
        with np.load(out,allow_pickle=False) as z:
            req(z['ok'].shape==(1,) and z['err'].shape==(1,),'model worker schema')
            if not bool(z['ok'][0]):
                err=str(z['err'][0])
                req(model_error(err),'unexpected model error: '+err)
                return None,'MODEL_DOMAIN: '+err,factors,peak
            f,hp,hc=z['f'],z['hp'][0],z['hc'][0]
            req(f.shape==hp.shape==hc.shape==ctx['f'].shape and np.allclose(f,ctx['f']),'waveform frequency mismatch')
            if not (np.isfinite(hp).all() and np.isfinite(hc).all()): return None,'NONFINITE_MODEL_OUTPUT',factors,peak
            if not (np.any(hp!=0) or np.any(hc!=0)): return None,'ZERO_MODEL_OUTPUT',factors,peak
            try:
                a=cv.projected(f,hp,hc,ctx,sample,rc)
            except ValueError as exc:
                if str(exc)=='projected waveform nonfinite or zero':
                    return None,'NONFINITE_OR_ZERO_PROJECTED_MODEL_OUTPUT',factors,peak
                raise
            req(dig(a)==q.project_fingerprint(f,hp,hc,ctx,sample,rc),'projection implementations differ')
        return a,None,factors,peak

def reference_hw(root,rec,ctx,mods):
    q,pm=mods[-2:]
    stem,m=q.verified_metadata(root,rec,pm)
    p=filehash(root/'cache_module1'/f'{stem}.npz',rec['basis_npz_sha256'])
    with np.load(p,allow_pickle=False) as z:
        req(np.array_equal(z['fb'],ctx['fb']),'reference frequency mismatch')
        hw=np.array([z[f'href_{i}'].astype(complex)*ctx['sw'][i] for i in ctx['ifos']],dtype='<c16')
    req(np.isfinite(hw).all() and np.linalg.norm(hw)>0,'invalid reference')
    return hw

def parity(a,hw):
    err=float(np.linalg.norm(a.astype(complex)-hw)/np.linalg.norm(hw))
    req(math.isfinite(err) and err<=REF_RTOL,'reference reconstruction parity exceeded')
    return err

def w0g(repo,expected):
    rp=filehash(OUT/'W0A_ROSTER.json',expected)
    r=read(rp)
    req(r['status']=='W0A_REFERENCE_ROSTER_SEALED_W0G_REQUIRED' and r['conditional_W0G_route_approved'] is True,'W0a not sealed')
    start_stage('W0G'); tick=time.monotonic()
    line,gen,mods,recs,man,rr=common(repo)
    req(line==r['lineage'] and [x['event'] for x in r['rows']]==list(recs),'W0a lineage changed')
    deadline=tick+G_BUDGET-float(r['active_seconds'])
    req(deadline>time.monotonic(),'W0a+G budget exceeded')
    sp=mods[0]; jobs=[]; pairs=[]
    for i,ro in enumerate(r['rows'],1):
        ev=ro['event']; c,rec=recs[ev]
        ctx,prov,sample,ref=context(line,gen,mods,rec,man)
        req({'event':ev,'cohort':c,**ref,'archived_reference_matches':0}==ro,'reference roster changed')
        hw=reference_hw(Path(line['historical_roots'][0]),rec,ctx,mods)
        pair={'event':ev,'cohort':c,'parameter_sha256':ro['parameter_sha256'],'jobs':{}}
        for fam,model in FAMILY.items():
            req(time.monotonic()<deadline,'W0a+G budget exhausted')
            d=OUT/'jobs'/ev/fam; d.mkdir(parents=True,exist_ok=False)
            write_new(d/'START.json',{'event':ev,'family':fam,'parameter_sha256':ro['parameter_sha256']})
            t=time.monotonic()
            a,reason,factors,peak=generate_one(line,mods,rec,ctx,sample,fam,d,deadline,rr['rss_limit_KiB'])
            req(time.monotonic()-t<=G_JOB and time.monotonic()<deadline,'logical job budget exceeded')
            recj={'event':ev,'family':fam,'actual_model':model,'parameter_sha256':ro['parameter_sha256'],
              'context_sha256':sb(canonical(prov)),'retry_factors':factors,'worker_peak_RSS_sampled_KiB':peak,
              'seconds':time.monotonic()-t,'reason':reason,'status':'UNAVAILABLE' if a is None else 'AVAILABLE'}
            if a is not None:
                req(gen.array_valid(a,line['historical_geometry'][ev]['shape']),'projected array invalid')
                if fam=='XPHM': recj['reference_relative_L2_error']=parity(a,hw)
                ap=d/'array.npy'; write_new(ap,a,array=True)
                recj.update({'array':ap.relative_to(OUT).as_posix(),'file_sha256':sha(ap),'array_sha256':dig(a)})
            jp=d/'RESULT.json'; write_new(jp,recj)
            j={**recj,'receipt':jp.relative_to(OUT).as_posix(),'receipt_sha256':sha(jp)}
            jobs.append(j); pair['jobs'][fam]=j
            del a
        pair['available']=all(x['status']=='AVAILABLE' for x in pair['jobs'].values())
        pairs.append(pair); del ctx,hw; gc.collect()
        guard_resources(sp,2*line['payload_bytes'],rr['rss_limit_KiB'])
        print(f'[{i}/44] {ev}: pair '+('available' if pair['available'] else 'unavailable'),file=sys.stderr,flush=True)
    req(len(jobs)==88 and len(pairs)==44 and time.monotonic()<deadline,'job count or budget failure')
    n=sum(x['available'] for x in pairs)
    m={'status':'W0G_PAIRS_SEALED_REVIEW_REQUIRED' if n else 'W0B_NOT_TESTABLE_NO_PAIRS',
       'lineage':line,'roster_sha256':expected,'pairs':pairs,'logical_jobs':88,
       'available_pairs':n,'internal_model_calls':sum(1 if j['family']=='XPHM' else len(j['retry_factors']) for j in jobs),
       'active_runner_seconds':r['active_seconds']+time.monotonic()-tick,
       'strain_access':False,'o4c_access':False,'qualification_authorized':False}
    req(m['internal_model_calls']<=176,'model-call limit')
    req(frozen(repo)=={k:line[k] for k in ('freeze_commit','freeze_hashes','config')},'generation freeze changed')
    req(time.monotonic()<deadline,'generation seal deadline exceeded')
    m['active_runner_seconds']=r['active_seconds']+time.monotonic()-tick
    write_new(OUT/'W0G_MANIFEST.json',m)
    emit({k:m[k] for k in ('status','logical_jobs','available_pairs','internal_model_calls','active_runner_seconds','o4c_access','qualification_authorized')}|
        {'manifest_sha256':sha(OUT/'W0G_MANIFEST.json')})

def stack(v):
    a=np.asarray(v,dtype='<c16')
    req(a.ndim==2,'stack shape')
    return np.concatenate([w for row in a for w in (row.real,row.imag)]).astype('<f8',copy=False)

def gls(Q,J,T,dr):
    """Single arm; QR parity and Woodbury without dense observation matrices."""
    req(Q.ndim==2 and J.ndim==2 and Q.shape[0]==J.shape[0]==len(T)==len(dr),'GLS geometry')
    req(all(np.isfinite(x).all() for x in (Q,J,T,dr)),'nonfinite GLS geometry')
    q,r=np.linalg.qr(Q,mode='reduced')
    if r.shape[0]:
        diag=np.abs(np.diag(r))
        req(len(diag)==Q.shape[1] and np.min(diag)>QR_RTOL*np.max(diag),'rank-deficient stored basis')
        req(float(np.max(np.abs(q.T@q-np.eye(q.shape[1]))))<=QR_RTOL,'QR orthogonality')
    del r
    proj=lambda v:v-q@(q.T@v)
    t=proj(T); d=proj(dr); j=proj(J); del q
    v=np.column_stack((t,d))
    cp=v-j@np.linalg.solve(np.eye(j.shape[1])+j.T@j,j.T@v)
    ct,cd=cp[:,0],cp[:,1]
    I=float(t@ct); b=float(ct@d); D=float(d@cd)
    req(np.isfinite([I,b,D]).all(),'nonfinite GLS arithmetic')
    if I<=0: return {'status':'UNASSESSABLE','reason':'NONPOSITIVE_INFORMATION'}
    alt=float(t@cd); scale=max(abs(b),abs(alt),math.sqrt(max(0.,I*D)),np.finfo(float).tiny)
    req(abs(b-alt)<=GLS_RTOL*scale,'GLS numerator parity')
    z=b/math.sqrt(I); lam=b/I; sig=1/math.sqrt(I)
    req(np.isfinite([z,lam,sig]).all() and D>=-GLS_RTOL*max(1.,abs(D)),'invalid energy or scale')
    orth=D-z*z
    req(orth>=-GLS_RTOL*max(1.,abs(D),z*z),'Cauchy energy check')
    return {'status':'VALID','I_m_minus4':I,'b_m_minus2':b,'Lambda_app_m2':lam,'sigma_lin_m2':sig,
            'z':z,'D':D,'orthogonal_energy':max(0.,orth),'numerator_parity_error':abs(b-alt)}

def guard_arm(a,phase_factor,smin,time_ok):
    if a['status']!='VALID': return a
    lam=a['Lambda_app_m2']
    ph=abs(lam)*phase_factor
    req(np.isfinite(ph),'nonfinite Taylor screen')
    a.update({'max_abs_phase_rad':ph,'Lambda_app_over_s_min':lam/smin,
        'Lambda_app_over_half_grid':lam/(8*smin),'sigma_lin_over_s_min':a['sigma_lin_m2']/smin,
        'exceeds_half_grid':abs(lam)>8*smin})
    if not time_ok or ph>PHASE_MAX:
        a['status']='UNASSESSABLE'
        a['reason']='TIME_BOUNDARY' if not time_ok else 'LINEAR_PROJECTION_OUTSIDE_SMALL_PHASE_DOMAIN'
    return a

def event_result(ev,c,arms,factor,extra=None):
    valid=all(arms[s]['status']=='VALID' for s in 'AB')
    b=max(abs(arms[s]['z']) for s in 'AB') if valid else None
    status=('LOW' if b<.3 else 'LARGE' if b>=1 else 'INTERMEDIATE') if valid else 'UNASSESSABLE'
    return {'event':ev,'cohort':c,'arms':arms,'B_e':b,'classification':status,
            'phase_factor_per_m2':factor,**(extra or {})}

def summarize(events,grid):
    req(len(events)==sum(COUNTS.values()) and len({e['event'] for e in events})==44,'fixed roster count')
    result={}; low_all=True; missing=False; triggers=[]
    for c,n in COUNTS.items():
        es=[e for e in events if e['cohort']==c]
        req([e['event'] for e in es]==grid[c]['events'] and len(es)==n,'cohort order')
        cnt={x:sum(e['classification']==x for e in es) for x in ('LOW','INTERMEDIATE','LARGE','UNASSESSABLE')}
        req(sum(cnt.values())==n,'classification count')
        cats={}
        if cnt['LARGE']>=config()['large_counts'][c]: triggers.append(c+':EVENT_COUNT')
        if cnt['LOW']<config()['low_counts'][c]: low_all=False
        if cnt['UNASSESSABLE']: missing=True; low_all=False
        for arm in 'AB':
            ok=[e for e in es if e['arms'][arm]['status']=='VALID']
            I=math.fsum(e['arms'][arm]['I_m_minus4'] for e in ok)
            b=math.fsum(e['arms'][arm]['b_m_minus2'] for e in ok)
            x={'valid_terms':len(ok),'planned_terms':n,'missing_terms':n-len(ok),'I_m_minus4':I,'b_m_minus2':b,
               'included_events':[e['event'] for e in ok],'missing_events':[e['event'] for e in es if e not in ok]}
            if len(ok)!=n:
                x['status']='PARTIAL_NOT_DECISION_ELIGIBLE'; missing=True; low_all=False
            else:
                req(I>0 and np.isfinite([I,b]).all(),'catalogue information invalid')
                lam=b/I; sig=1/math.sqrt(I); z=b/math.sqrt(I); smin=grid[c]['s_min']
                ph=max(abs(lam)*e['phase_factor_per_m2'] for e in ok)
                req(np.isfinite([lam,sig,z,ph]).all(),'catalogue arithmetic invalid')
                x.update({'Lambda_app_m2':lam,'sigma_cat_lin_m2':sig,'z_cat':z,'max_abs_phase_rad':ph,
                  'Lambda_app_over_s_min':lam/smin,'Lambda_app_over_half_grid':lam/(8*smin),
                  'sigma_cat_lin_over_s_min':sig/smin,'exceeds_half_grid':abs(lam)>8*smin,
                  'status':'VALID' if ph<=PHASE_MAX else 'COMMON_PHASE_GUARD'})
                if x['status']!='VALID': missing=True; low_all=False
                elif abs(z)>=1:
                    triggers.append(c+':CATALOG_'+arm); low_all=False
            cats[arm]=x
        vals=[e['B_e'] for e in es if e['B_e'] is not None]
        stats=None if not vals else {'n':len(vals),'min':min(vals),'median':float(np.median(vals)),'max':max(vals)}
        signed={}
        for arm in 'AB':
            vv=[e['arms'][arm] for e in es if e['arms'][arm]['status']=='VALID']
            signed[arm]={k:({'n':len(vv),'min':min(v[k] for v in vv),'median':float(np.median([v[k] for v in vv])),'max':max(v[k] for v in vv)} if vv else None)
                         for k in ('z','Lambda_app_m2','Lambda_app_over_s_min','Lambda_app_over_half_grid') if all(k in v for v in vv)}
        result[c]={'events_planned':n,'counts':cnt,'catalogue':cats,'valid_B_e_summary':stats,'signed_valid_arm_summary':signed,
                   'max_abs_valid_complete_catalogue_z':max(abs(x['z_cat']) for x in cats.values()) if all(x['status']=='VALID' for x in cats.values()) else None}
    decision=('W0_RELATIVE_WAVEFORM_LIMITED' if triggers else
              'W0_RELATIVE_SYSTEMATIC_LOW_SCREEN' if low_all and not missing else
              'W0B_INCONCLUSIVE' if missing else 'W0_MIXED_OR_INTERMEDIATE')
    return {'decision':decision,'triggers':triggers,'cohorts':result,'prior_decision':'FURTHER_WORK_NO_D1B',
      'statistical_independence_established':False,'qualification_authorized':False,'o4c_access_authorized':False,
      'interpretation':'Conditional relative model-family disagreement at fixed historical XPHM reference points, not physical measurement or absolute waveform error.'}

def checked_array(j,geo):
    req(j['family'] in FAMILY and '/' not in j['event'] and j['event'] not in ('.','..'),'invalid job path')
    stem=f"jobs/{j['event']}/{j['family']}"
    req(j['receipt']==stem+'/RESULT.json','unexpected job receipt path')
    jp=filehash(OUT/j['receipt'],j['receipt_sha256'])
    req(read(jp)=={k:v for k,v in j.items() if k not in ('receipt','receipt_sha256')},'attempt receipt mismatch')
    if j['status']!='AVAILABLE':
        req(j['status']=='UNAVAILABLE' and bool(j['reason']),'invalid unavailable job')
        return None
    req(j['array']==stem+'/array.npy','unexpected job array path')
    p=filehash(OUT/j['array'],j['file_sha256'])
    a=np.load(p,allow_pickle=False)
    req(a.dtype==np.dtype('<c8') and list(a.shape)==geo['shape'] and np.isfinite(a).all() and
        np.any(a!=0) and dig(a)==j['array_sha256'],'array integrity')
    return a

def project_worker(repo,ev,expected):
    # Private isolated event worker. Only already sealed generated arrays.
    req(read(OUT/'W0B_AUTH.json')['manifest_sha256']==expected,'worker authorization missing')
    m=read(filehash(OUT/'W0G_MANIFEST.json',expected)); line=m['lineage']
    req(git(repo,'rev-parse','HEAD').decode().strip()==line['freeze_commit'],'worker freeze commit changed')
    for x,h in line['freeze_hashes'].items():
        filehash(repo/PREFIX/x,h)
    r=read(filehash(OUT/'W0A_ROSTER.json',m['roster_sha256']))
    ro=next(x for x in r['rows'] if x['event']==ev)
    p=next(x for x in m['pairs'] if x['event']==ev)
    work=OUT/'projection'/ev
    req(read(work/'START.json')=={'event':ev,'manifest_sha256':expected},'worker event authorization missing')
    gen=support(); mods=gen.support(); sp,retry,cv,rd,q,pm=mods
    root,pe=map(Path,line['historical_roots']); pm.source_chain(root)
    rec=q.get_records(read(filehash(PLAN,PLAN_SHA)),pm)[ev][1]
    geo=line['historical_geometry'][ev]; c=p['cohort']; smin=line['grid'][c]['s_min']
    req(ro['context']==pinned_context(ro) and p['parameter_sha256']==ro['parameter_sha256'] and p['cohort']==ro['cohort'],'pair lineage mismatch')
    for fam,model in FAMILY.items():
        j=p['jobs'][fam]
        req(j['event']==ev and j['family']==fam and j['actual_model']==model and j['parameter_sha256']==ro['parameter_sha256']
            and j['context_sha256']==sb(canonical(ro['context'])),'job lineage mismatch')
    X,E=(checked_array(p['jobs'][fam],geo) for fam in FAMILY)
    if not p['available']:
        req(X is None or E is None,'unavailable pair inconsistency')
        result=event_result(ev,c,{s:{'status':'UNASSESSABLE','reason':'PAIR_UNAVAILABLE'} for s in 'AB'},None)
        write_new(work/'RESULT.json',result); return
    req(X is not None and E is not None,'sealed pair missing')
    stem,meta=q.verified_metadata(root,rec,pm)
    bp=filehash(root/'cache_module1'/f'{stem}.npz',rec['basis_npz_sha256'])
    with np.load(bp,allow_pickle=False) as z:
        fb=z['fb']; K=float(z['K']); ifos=meta['ifos']; df=fb[1]-fb[0]
        req(ifos==geo['ifos'] and dig(np.asarray(fb,dtype='<f8'))==geo['frequency_sha256']
            and np.isfinite(K) and K==float(meta['K']) and K!=0,'geometry or K mismatch')
        req(np.allclose(np.diff(fb),df,rtol=1e-8,atol=1e-10)
            and len(fb)<=round(1/(df*rd.TIME_STEP))<=rd.MAX_FFT,'FFT dimensions')
        sw={}; href={}
        for i in ifos:
            w=z[f'sw_{i}'].astype(np.float64)
            with np.errstate(divide='ignore',invalid='ignore'):
                sw[i]=np.sqrt(4*df/(4*df/w**2))
            href[i]=z[f'href_{i}'].astype(complex)
            req(dig(np.asarray(sw[i],dtype='<f8'))==ro['context']['whitening_sha256'][i],'weight reconstruction mismatch')
        hw={i:href[i]*sw[i] for i in ifos}
        pr=parity(X,np.array([hw[i] for i in ifos]))
        coarse=rd.original_refine(root)
        def aligned(a):
            ar={i:a[k].astype(complex) for k,i in enumerate(ifos)}
            rw,t,amp=rd.continuous_refine(ar,hw,fb,coarse)
            st=stack(np.array([rw[i] for i in ifos]))
            req(np.isfinite(st).all() and np.isfinite([t,amp.real,amp.imag]).all(),'invalid refinement')
            return st,{'delay_s':float(t),'amplitude':[float(amp.real),float(amp.imag)],
                        'residual_sha256':dig(st),'residual_norm':float(np.linalg.norm(st))}
        try:
            dx,rx=aligned(X); de,re=aligned(E)
        except (ValueError,RuntimeError) as exc:
            if str(exc) not in ('zero/nonfinite norm','continuous local optimization failed','invalid refinement'):
                raise
            fac=float(np.max(np.abs(K*fb**3)))
            result=event_result(ev,c,{s:{'status':'UNASSESSABLE','reason':'REFINEMENT_DEGENERACY: '+str(exc)} for s in 'AB'},fac)
            write_new(work/'RESULT.json',result); return
        delta=de-dx; del dx,de
        # Exact historical tangent multiplication order; stack already-weighted vectors.
        T=stack(np.array([(1j*K*fb**3*href[i])*sw[i] for i in ifos]))
        J=z['J'].astype(np.float64)
        factor=float(np.max(np.abs(K*fb**3)))
        timeok=abs(rx['delay_s'])<TIME_MAX and abs(re['delay_s'])<TIME_MAX
        arms={}
        for s in 'AB':
            Q=z['Q'+s].astype(np.float64)
            a=gls(Q,J,T,delta); del Q; gc.collect()
            if s=='A' and a['status']=='VALID':
                old=float(meta['sigma_lin']); err=abs(a['sigma_lin_m2']/old-1)
                req(err<=A_SIGMA_RTOL,'cached A sigma parity failed')
                a['historical_A_sigma_relative_error']=err
            arms[s]=guard_arm(a,factor,smin,timeok)
    result=event_result(ev,c,arms,factor,{'reference_relative_L2_error':pr,'refinement_XPHM':rx,'refinement_EOB':re,
      'raw_difference_norm':float(np.linalg.norm(E.astype(complex)-X.astype(complex))),
      'matched_refined_difference_norm':float(np.linalg.norm(delta)),
      'matched_refined_difference_sha256':dig(delta),'historical_reference_network_snr':float(meta['snr_ref'])})
    write_new(work/'RESULT.json',result)

def pinned_context(ro):
    # Explicitly compare against original pinned generation context, never against a new fit.
    man=read(filehash(GEN/'manifest.json',GEN_MAN))
    old=read(filehash(GEN/'contexts'/f"{ro['event']}.json",man['context_sha256'][ro['event']]))
    return {k:v for k,v in old.items() if k!='setup_seconds'}

def w0b(repo,expected):
    m=read(filehash(OUT/'W0G_MANIFEST.json',expected))
    req(m['status']=='W0G_PAIRS_SEALED_REVIEW_REQUIRED' and m['available_pairs']>0,'no sealed available pairs')
    start_stage('W0B'); tick=time.monotonic()
    line,gen,mods,recs,man,rr=common(repo)
    req(line==m['lineage'] and m['logical_jobs']==88 and len(m['pairs'])==44 and
         m['internal_model_calls']<=176 and m['active_runner_seconds']<=G_BUDGET,'generation seal mismatch')
    req([p['event'] for p in m['pairs']]==list(recs),'sealed roster order mismatch')
    ro=read(filehash(OUT/'W0A_ROSTER.json',m['roster_sha256']))
    req(ro['lineage']==line and len(ro['rows'])==44,'sealed W0a lineage mismatch')
    write_new(OUT/'W0B_AUTH.json',{'manifest_sha256':expected,'explicit_projection_only':True})
    sp=mods[0]; events=[]; receipts=[]
    for i,p in enumerate(m['pairs'],1):
        ev=p['event']; work=OUT/'projection'/ev; work.mkdir(parents=True,exist_ok=False)
        write_new(work/'START.json',{'event':ev,'manifest_sha256':expected})
        peak=guarded([sys.executable,str(Path(__file__).resolve()),'--_project-worker','--repo',str(repo),
                      '--expected-sha256',expected,'--event',ev],work/'worker.log',
                      min(tick+B_BUDGET,time.monotonic()+B_JOB),sp,rr['rss_limit_KiB'],line['payload_bytes'])
        result=read(work/'RESULT.json')
        req(result['event']==ev and result['cohort']==p['cohort'],'projection receipt identity')
        events.append(result); receipts.append({'event':ev,'sha256':sha(work/'RESULT.json'),'peak_sampled_RSS_KiB':peak})
        print(f'[{i}/44] {ev} projection recorded',file=sys.stderr,flush=True)
    req(time.monotonic()-tick<B_BUDGET,'projection budget exceeded')
    result={'status':'W0B_COMPLETE_REVIEW_REQUIRED','lineage':line,'manifest_sha256':expected,
            'active_runner_seconds':time.monotonic()-tick,'events':events,'receipts':receipts,
            'summary':summarize(events,line['grid']),'strain_access':False,'o4c_access':False,'qualification_authorized':False}
    req(frozen(repo)=={k:line[k] for k in ('freeze_commit','freeze_hashes','config')},'projection freeze changed')
    req(time.monotonic()-tick<B_BUDGET,'projection seal deadline exceeded')
    result['active_runner_seconds']=time.monotonic()-tick
    write_new(OUT/'W0_REPORT.json',result)
    emit({'status':result['status'],'summary':result['summary'],'report_sha256':sha(OUT/'W0_REPORT.json')})

def historical_estimator_fixture(sp,root):
    # Extract the pinned class only. No driver import or historical sample evaluation.
    cls=sp.extract(root/'module1_event.py',{'Estimator'},{'np':np})['Estimator']
    Q=np.array([[1.,0.],[0.,1.],[0.,0.],[0.,0.],[0.,0.]])
    J=np.array([[.1,.2],[.4,.1],[.3,.2],[.1,.4],[.2,.5]])
    T=np.array([1.,2.,3.,4.,5.]); d=np.array([1.,0.,.1,.2,-.4])
    e=cls(Q,J,{3:T}); a=gls(Q,J,T,d)
    req(np.isclose(a['sigma_lin_m2'],e.sigma(3),rtol=1e-12) and
        np.isclose(a['Lambda_app_m2'],e.estimate(d,3),rtol=1e-12,atol=1e-14)
        and e.estimate(np.zeros(5),3)==0 and np.isclose(e.estimate(T,3),1.),
        'historical estimator toy parity mismatch')

def self_test():
    # Deterministic small, fabricated arithmetic fixtures only.
    Q=np.array([[1.,0.],[0.,1.],[0.,0.],[0.,0.],[0.,0.]])
    J=np.array([[.1,.2],[.4,.1],[.3,.2],[.1,.4],[.2,.5]])
    T=np.array([1.,2.,3.,4.,5.]); d=np.array([1.,0.,.1,.2,-.4])
    P=np.eye(5)-Q@Q.T; t=P@T; dr=P@d
    C=np.eye(5)+P@J@J.T@P; a=gls(Q,J,T,d)
    assert np.isclose(a['I_m_minus4'],t@np.linalg.solve(C,t),rtol=1e-13)
    assert np.isclose(a['b_m_minus2'],t@np.linalg.solve(C,dr),rtol=1e-13)
    assert gls(Q,J,T,np.zeros(5))['z']==0
    assert np.isclose(gls(Q,J,T,T)['Lambda_app_m2'],1.)
    assert np.array_equal(stack([[1+2j,3+4j],[5+6j,7+8j]]),[1,3,2,4,5,7,6,8])
    assert guard_arm(dict(a,Lambda_app_m2=.2),1.,1.,True)['status']=='UNASSESSABLE'
    assert guard_arm(dict(a,Lambda_app_m2=.1),1.,1.,True)['status']=='VALID'
    def fixture(z,missing=0,large=0):
        es=[]; g={}
        for c,n in COUNTS.items():
            ids=[f'{c}_{i}' for i in range(n)]; g[c]={'events':ids,'s_min':1.}
            for i,ev in enumerate(ids):
                v=1.1 if c=='search' and i<large else z
                aa={'I_m_minus4':1.,'b_m_minus2':v,'Lambda_app_m2':v,'sigma_lin_m2':1.,'z':v,'status':'VALID'}
                if c=='search' and i>=n-missing: aa={'status':'UNASSESSABLE'}
                es.append(event_result(ev,c,{s:dict(aa) for s in 'AB'},.001))
        return es,g
    assert summarize(*fixture(.02))['decision']=='W0_RELATIVE_SYSTEMATIC_LOW_SCREEN'
    assert summarize(*fixture(.29))['decision']=='W0_RELATIVE_WAVEFORM_LIMITED' # coherent small event offsets
    assert summarize(*fixture(0.,missing=1))['decision']=='W0B_INCONCLUSIVE'
    assert summarize(*fixture(0.,missing=1,large=12))['decision']=='W0_RELATIVE_WAVEFORM_LIMITED'
    es,g=fixture(.02)
    for i,e in enumerate(es):
        e['phase_factor_per_m2']=100.
    assert summarize(es,g)['decision']=='W0B_INCONCLUSIVE'
    e,g=fixture(.5)
    for i,v in enumerate(e):
        if i%2:
            for a in v['arms'].values():
                for k in ('b_m_minus2','Lambda_app_m2','z'): a[k]*=-1
    assert summarize(e,g)['decision']=='W0_MIXED_OR_INTERMEDIATE'
    assert model_error('ValueError: ringdown frequency above Nyquist')
    assert not model_error('ImportError: package')
    emit({'status':'W0_ARITHMETIC_AND_DECISION_SELF_TEST_PASS','historical_data_access':False,'waveform_calls':0})

def main():
    p=argparse.ArgumentParser(description=__doc__)
    m=p.add_mutually_exclusive_group(required=True)
    for x in ('self-test','precheck','authorize-w0a-with-conditional-w0g','authorize-w0g-only','authorize-w0b-only','_project-worker'):
        m.add_argument('--'+x,action='store_true')
    p.add_argument('--repo',type=Path); p.add_argument('--expected-sha256'); p.add_argument('--event')
    a=p.parse_args()
    if a.self_test: self_test(); return 0
    req(a.repo is not None,'--repo required')
    repo=a.repo.resolve(strict=True)
    if a._project_worker: project_worker(repo,a.event,a.expected_sha256); return 0
    if a.precheck:
        self_test()
        line,gen,mods,recs,man,rr=common(repo)
        req(not OUT.exists(),'existing W0 root: preserve prior record')
        emit({'status':'W0_PREFLIGHT_PASS_NOT_RUN','freeze_commit':line['freeze_commit'],
              'historical_events':len(recs),'reference_archives_allowlisted':0,'resource_snapshot':rr,
              'logical_generation_jobs_max':88,'generation_invoked':False,'projection_invoked':False,'o4c_access':False})
        return 0
    stage='W0A' if a.authorize_w0a_with_conditional_w0g else 'W0G' if a.authorize_w0g_only else 'W0B'
    was_started=(OUT/f'{stage}_START.json').exists()
    try:
        if stage=='W0A': w0a(repo)
        else:
            req(a.expected_sha256 and len(a.expected_sha256)==64,'explicit expected SHA-256 required')
            (w0g if stage=='W0G' else w0b)(repo,a.expected_sha256.lower())
    except BaseException as e:
        if not was_started and (OUT/f'{stage}_START.json').exists():
            write_new(OUT/f'{stage}_BLOCKED.json',{'status':stage+'_BLOCKED','error':f'{type(e).__name__}: {e}',
              'o4c_access':False,'qualification_authorized':False,'rerun_authorized':False})
        raise
    return 0
if __name__=='__main__': sys.exit(main())
