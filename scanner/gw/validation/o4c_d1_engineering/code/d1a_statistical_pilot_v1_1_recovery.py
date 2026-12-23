#!/usr/bin/env python3
"""One separately authorized memory-only continuation of the blocked D1-A v1 pilot."""
from __future__ import annotations
import argparse, gc, hashlib, inspect, json, math, os, shutil, signal, subprocess, sys, tempfile, time
from pathlib import Path
from types import SimpleNamespace
import fcntl
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
PARENT_CODE='373ba3ca36c8794ab7d9e95d22bdcb85e8f9530d26a8f39c39239428771e746f'
PARENT_COMMIT='864764f48c47ab173ef43091f36ff486f27e0505'
PARENT_ID='0fe37dc6e0f0b9a612af1686c8b29a6dc855c99c31ac930cd3ffe002a8e0e9a2'
PARENT_SECONDS=3172.995969658
FAILED_EVENT='GW230627_015337'
PARENT_N=25
PARENT_RSS_LIMIT=6660550
if hashlib.sha256((HERE/'d1a_statistical_pilot_v1.py').read_bytes()).hexdigest()!=PARENT_CODE:
    raise RuntimeError('original frozen pilot code hash mismatch')
import d1a_statistical_pilot_v1 as v1
from d1a_statistical_pilot_v1 import (np,req,digest,sha_bytes,keys,rng,expected_keys,expected_pool,
    support,pool_table,validate_event,resources,checkpoint_verify,analyze,disposition,
    GEN,GEN_MANIFEST,COHORTS,METHODS,L,N,G,EVENT_SCANS,TOTAL,BUDGET,PREFIX)
req(Path(v1.__file__).resolve()==HERE/'d1a_statistical_pilot_v1.py','original import mismatch')
PARENT=v1.OUT
OUT=PARENT.with_name('D1A_statistical_pilot_v1_1_recovery')
DOC='D1A_MEMORY_RECOVERY_PROTOCOL_v1.1.md'
CONFIG='D1A_MEMORY_RECOVERY_CONFIG_v1.1.json'
FREEZE='D1A_MEMORY_RECOVERY_FREEZE_v1.1.sha256'
FILES=[f'code/{Path(__file__).name}',DOC,CONFIG]

class RowFile:
    """Little endian float64, C-order row storage; no process memory mapping."""
    def __init__(self,path,shape):
        self.shape=tuple(shape); self.d=shape[-1]; self.rowbytes=8*self.d
        req(len(shape)==4 and all(int(x)>0 for x in shape),'invalid row geometry')
        self.fd=os.open(path,os.O_CREAT|os.O_EXCL|os.O_RDWR,0o600)
        os.ftruncate(self.fd,math.prod(shape)*8)
    def offset(self,key):
        req(len(key)==3 and all(0<=i<n for i,n in zip(key,self.shape[:3])),'row bounds')
        a,b,c=key; return ((a*self.shape[1]+b)*self.shape[2]+c)*self.rowbytes
    def __setitem__(self,key,x):
        x=np.asarray(x); req(x.shape==(self.d,) and x.dtype==np.dtype('<f8'),'row format')
        buf=memoryview(np.ascontiguousarray(x)).cast('B'); off=self.offset(key); done=0
        while done<len(buf):
            n=os.pwrite(self.fd,buf[done:],off+done); req(n>0,'short residual write'); done+=n
    def __getitem__(self,key):
        off=self.offset(key); out=bytearray(self.rowbytes); done=0
        while done<len(out):
            b=os.pread(self.fd,len(out)-done,off+done); req(bool(b),'short residual read')
            out[done:done+len(b)]=b; done+=len(b)
        return np.frombuffer(out,dtype='<f8')
    def flush(self): os.fsync(self.fd)
    def close(self): os.close(self.fd)

def recovery_config():
    return {'version':'1.1','scope':'memory-only continuation; not a new independent pilot',
        'original_commit':PARENT_COMMIT,'original_code_sha256':PARENT_CODE,'original_run_id':PARENT_ID,
        'original_active_runner_seconds':PARENT_SECONDS,'completed_events_to_preserve':25,'completed_scans_to_preserve':52000,
        'first_event_to_recompute':FAILED_EVENT,'remaining_unique_scans':39520,'recovery_authorizations_max':1,
        'total_active_runner_seconds_limit':BUDGET,'worker_RSS_ceiling_KiB':PARENT_RSS_LIMIT,
        'original_design':v1.config(),'residual_storage':'bounded positional I/O, little endian float64 C-order rows; no mmap',
        'original_state_mutation_allowed':False,'qualification_authorized':False,'o4c_access':False,'strain_access':False}

def regular(path):
    req(path.is_file() and not path.is_symlink(),'missing or symlink file: '+str(path)); return path

def hashes(gen,folder,names):
    req(folder.is_dir() and not folder.is_symlink(),'invalid event directory')
    req({p.name for p in folder.iterdir()}==set(names),'unexpected event files: '+str(folder))
    return {n:gen.sha(regular(folder/n)) for n in names}

def inspect_parent(gen,line,man,recs,plan):
    req(PARENT.is_dir() and not PARENT.is_symlink(),'original run directory missing')
    with regular(PARENT/'runner.lock').open('rb') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state=gen.read(regular(PARENT/'state.json')); sh=gen.sha(PARENT/'state.json')
        oldline={**line,'freeze_commit':PARENT_COMMIT}
        req(state['lineage']==oldline and state['run_id']==sha_bytes(gen.canonical(oldline))==PARENT_ID,'original frozen lineage mismatch')
        req(state['status']=='D1A_PILOT_BLOCKED' and state['active_event']==FAILED_EVENT and state['blockers']==['RuntimeError: worker RSS limit exceeded'] and state['active_runner_seconds']==PARENT_SECONDS,'original failure mismatch')
        req(state.get('report_sha256') is None and state.get('disposition') is None and not (PARENT/'report.json').exists() and not (PARENT/'catalog').exists(),'original report/outcome already present')
        req(state['qualification_authorized'] is False and state['o4c_access'] is False and state['strain_access'] is False,'original scope changed')
        events=[ev for c in COHORTS for ev in line['grid'][c]['events']]
        req(len(events)==44 and events[PARENT_N]==FAILED_EVENT,'original event order mismatch')
        done=state['completed']; req([a['event'] for a in done]==events[:PARENT_N] and sum(a['scans'] for a in done)==52000,'original completed prefix mismatch')
        req({p.name for p in (PARENT/'events').iterdir()}==set(events[:PARENT_N+1]),'unexpected original event directories')
        records={}
        for a in done:
            ev=a['event']; c=recs[ev][0]; gg=line['grid'][c]; folder=PARENT/'events'/ev
            _,r=validate_event(gen,folder,c,gg,man); req(r==a,'original checkpoint receipt mismatch: '+ev)
            h=hashes(gen,folder,('job.json','worker.log','profiles.npy','observations.json'))
            req(h['profiles.npy']==a['profiles_sha256'] and h['observations.json']==a['observations_sha256'],'original receipt hashes changed')
            req(gen.read(folder/'job.json')=={'event':ev,'cohort':c,'event_index':gg['events'].index(ev),'grid':gg,'plan':str(plan)},'original job mismatch')
            records[ev]=h
            print(f'[preserved checkpoint {len(records)}/25] {ev}',file=sys.stderr,flush=True)
        part=PARENT/'events'/FAILED_EVENT
        partial=hashes(gen,part,('job.json','temporary_residuals.npy','worker.log'))
        c=recs[FAILED_EVENT][0]; gg=line['grid'][c]
        req(gen.read(part/'job.json')=={'event':FAILED_EVENT,'cohort':c,'event_index':gg['events'].index(FAILED_EVENT),'grid':gg,'plan':str(plan)},'partial job mismatch')
        expected_bytes=2*L*N*2*math.prod(line['generation_lineage']['geometry'][FAILED_EVENT]['shape'])*8
        req((part/'temporary_residuals.npy').stat().st_size==expected_bytes+128==3774251648,'partial residual size changed')
        req((part/'worker.log').stat().st_size==0,'partial worker log changed since reported failure')
        req(gen.sha(PARENT/'state.json')==sh,'original state changed during readback')
        return state,{'parent_commit':PARENT_COMMIT,'parent_run_id':PARENT_ID,'parent_state_sha256':sh,
            'parent_status':state['status'],'prior_active_runner_seconds':PARENT_SECONDS,'completed_events':25,'completed_scans':52000,
            'abandoned_event':FAILED_EVENT,'abandoned_partial_sha256':partial,'abandoned_partial_bytes':expected_bytes+128,
            'completed_event_file_sha256':records,'remaining_unique_scans':39520,'original_report_exists':False}

def precheck(repo,plan):
    req(v1.OUT==PARENT,'original output binding changed')
    gen,mods,line,man,recs,rr=v1.preflight(repo,plan); head=line['freeze_commit']
    gen.git(repo,'merge-base','--is-ancestor',PARENT_COMMIT,head)
    req(HERE==(repo/PREFIX/'code').resolve(),'run frozen recovery code only')
    for x in FILES+[FREEZE]:
        req((repo/PREFIX/x).read_bytes()==gen.git(repo,'show',f'HEAD:{PREFIX}/{x}'),'recovery bytes mismatch: '+x)
    req((repo/PREFIX/FREEZE).read_text().splitlines()==[gen.sha(repo/PREFIX/x)+'  '+x for x in FILES],'recovery freeze checksum')
    req(gen.read(repo/PREFIX/CONFIG)==recovery_config(),'recovery configuration mismatch')
    for x,h in line['pilot_file_hashes'].items():
        req(sha_bytes(gen.git(repo,'show',f'{PARENT_COMMIT}:{PREFIX}/{x}'))==h,'original freeze changed')
    old,receipt=inspect_parent(gen,line,man,recs,plan)
    line['memory_recovery']={'freeze_commit':head,'file_hashes':{x:gen.sha(repo/PREFIX/x) for x in FILES+[FREEZE]},'parent':receipt,'config':recovery_config()}
    rr['worker_rss_limit_KiB']=min(rr['worker_rss_limit_KiB'],PARENT_RSS_LIMIT)
    req(not OUT.is_symlink() and OUT.parent.resolve(strict=True)==OUT.parent,'recovery output root invalid')
    return gen,mods,line,man,recs,rr,old,receipt

def initialize(gen,line,old,receipt):
    req(not OUT.exists(),'preserve existing recovery directory')
    with regular(PARENT/'runner.lock').open('rb') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        req(gen.sha(PARENT/'state.json')==receipt['parent_state_sha256'],'parent state changed after precheck')
        OUT.mkdir(exist_ok=False)
        for a in old['completed']:
            ev=a['event']; h=receipt['completed_event_file_sha256'][ev]; dest=OUT/'events'/ev; dest.mkdir(parents=True,exist_ok=False)
            for n,sha in h.items():
                src=regular(PARENT/'events'/ev/n); req(gen.sha(src)==sha,'parent checkpoint changed at copy')
                with src.open('rb') as f,(dest/n).open('xb') as g: shutil.copyfileobj(f,g,1024*1024); g.flush(); os.fsync(g.fileno())
                req(gen.sha(dest/n)==sha,'checkpoint copy mismatch')
        req(gen.sha(PARENT/'state.json')==receipt['parent_state_sha256'],'parent state changed at copy')
        state={'status':'D1A_PILOT_PAUSED','lineage':line,'run_id':sha_bytes(gen.canonical(line)),
            'active_event':None,'completed':old['completed'],'active_runner_seconds':PARENT_SECONDS,'blockers':[],'sessions':[],
            'statistical_independence_established':False,'historical_pilot_execution_invoked':True,'qualification_authorized':False,
            'strain_access':False,'o4c_access':False,'memory_recovery_initialized':True,'original_run_id':PARENT_ID}
        gen.atomic(OUT/'state.json',state,new=True)


def worker(job_path):
    gen=support(); sp,_,_,rd,q,pm=gen.support(); j=gen.read(job_path)
    root=(Path.home()/'gw').resolve(strict=True); pe=(Path.home()/'gwdata/pe').resolve(strict=True)
    run=OUT; ev=j['event']; work=run/'events'/ev
    st=gen.read(run/'state.json')
    req(job_path==work/'job.json' and st['status']=='D1A_PILOT_IN_PROGRESS' and st['active_event']==ev and j['grid']==st['lineage']['grid'][j['cohort']],'worker not authorized')
    req(pm.EVENT.fullmatch(ev) is not None and gen.sha(GEN/'manifest.json')==GEN_MANIFEST,'worker generation manifest mismatch')
    pm.source_chain(root)
    plan=Path(j['plan']); req(gen.sha(plan)==gen.PLAN_SHA,'worker plan hash mismatch')
    c,rec=q.get_records(gen.read(plan),pm)[ev]; req(c==j['cohort'],'worker cohort mismatch')
    man=gen.read(GEN/'manifest.json'); geo=man['lineage']['geometry'][ev]; ctx=gen.read(GEN/'contexts'/f'{ev}.json')
    req(gen.sha(GEN/'contexts'/f'{ev}.json')==man['context_sha256'][ev],'context changed')
    stem,_=q.verified_metadata(root,rec,pm)
    req(gen.sha(pm.safe_path(root,'cache_module1/'+stem+'.npz'))==geo['basis_npz_sha256'] and gen.sha(pm.safe_path(root,'f5/f5_results.csv'))==man['lineage']['f5_sha256'],'basis/f5 changed')
    req(gen.sha(pm.safe_path(pe,rec['pe_file']))==geo['pe_sha256'],'PE changed')
    sys.path.insert(0,str(root))
    import residual_check as rc
    import module1_run as hist
    import module1_event as me
    req(hist.code_hash()[0]==pm.V1 and rc.read_strain is hist._forbidden and rc.segment is hist._forbidden,'strain guard mismatch')
    args=SimpleNamespace(cache=str(root/'cache_module1'),pe_dir=str(pe),f5=str(root/'f5/f5_results.csv'),n=800)
    e=hist.load(args,ev,rec['label'],{'file':rec['pe_file']},pm.V1)
    fb=e['fb']; ifos=e['meta']['ifos']; sw=e['net'].sw
    req(ifos==geo['ifos'] and digest(np.asarray(fb,dtype='<f8'))==geo['frequency_sha256'],'frequency provenance')
    req(all(digest(np.asarray(sw[i],dtype='<f8'))==ctx['whitening_sha256'][i] and digest(np.asarray(e['sb'][i].mean_factor(fb),dtype='<c16'))==ctx['mean_calibration_sha256'][i] for i in ifos),'whitening/calibration mismatch')
    req(np.allclose(np.diff(fb),fb[1]-fb[0],rtol=1e-8,atol=1e-10) and len(fb)<=round(1/((fb[1]-fb[0])*rd.TIME_STEP))<=rd.MAX_FFT,'FFT dimensions')
    hw={i:e['href'][i]*sw[i] for i in ifos}; req(all(np.isfinite(v).all() for v in hw.values()),'reference invalid')
    env=sp.extract(root/'module3_run.py',{'Scan','split_w','stack_w'},{'np':np,'me':me})
    cal=sp.extract(root/'module1_catalog.py',{'cal_error_fn'},{'np':np})['cal_error_fn']; coarse=rd.original_refine(root)
    gg=j['grid']; grid=np.asarray(gg['grid']); ti=gg['truth_indices']; req(ev==gg['events'][j['event_index']],'event order')
    ci=COHORTS.index(c); ei=j['event_index']; d=2*math.prod(geo['shape']); tab=pool_table(man,ev)
    waves={}
    for pool,rows in tab.items():
        for a in rows:
            p=GEN/a['array']; req(gen.sha(p)==a['array_file_sha256'],'waveform file changed')
            v=np.load(p,allow_pickle=False); req(gen.array_valid(v,geo['shape']) and digest(v)==a['waveform_sha256'],'waveform payload invalid')
            waves[a['waveform_sha256']]=v
    # Retain exact residual rows once, then read the same bytes from both subspaces.
    # Disk-backed per-event matrix avoids holding two huge Scan objects in RAM.
    temp=work/'temporary_residuals.raw'; req(not temp.exists(),'residual temp exists')
    R=RowFile(temp,(2,L,N,d)); obs=[]
    print('residual row I/O start; no mmap',flush=True)
    for level in range(12):
        for k in range(N):
            kk=expected_keys(ci,ei,level,k); nr=rng(kk[0]); cr=rng(kk[1])
            nz={i:nr.normal(size=len(fb))+1j*nr.normal(size=len(fb)) for i in ifos}
            cv=cal(e,cr)(); cw=env['split_w'](ifos,cv)
            nh=digest(np.asarray([nz[i] for i in ifos],dtype='<c16')); ch=digest(np.asarray(cv,dtype='<f8'))
            for lv in ((11,12) if level==11 else (level,)):
                pool=expected_pool(lv,k); a=tab[pool][k//2]; v=waves[a['waveform_sha256']].astype(np.complex128)
                truth=ti[lv] if lv<11 else ti[0]; lam=float(grid[truth]); ph=np.exp(1j*e['K']*fb**3*lam)
                dw={i:v[h]*ph+nz[i]+cw[i] for h,i in enumerate(ifos)}
                oh=digest(np.asarray([dw[i] for i in ifos],dtype='<c16'))
                req(all(np.isfinite(x).all() for x in dw.values()),'nonfinite observation')
                row={'level':lv,'trial':k,'truth_index':truth,'lambda':lam,'pool':pool,'candidate':a['candidate'],'waveform_sha256':a['waveform_sha256'],'parameter_sha256':a['parameter_sha256'],'rng_keys':kk,'gaussian_sha256':nh,'calibration_sha256':ch,'observation_sha256':oh,'fits':[]}
                for mi in range(2):
                    tick=time.perf_counter(); rw,t,amp=coarse(dw,hw,fb) if mi==0 else rd.continuous_refine(dw,hw,fb,coarse)
                    x=np.asarray(env['stack_w'](ifos,rw),dtype='<f8'); req(x.shape==(d,) and np.isfinite(x).all() and np.any(x!=0) and np.isfinite([t,amp.real,amp.imag]).all(),'invalid refinement')
                    R[mi,lv,k]=x
                    row['fits'].append({'method':METHODS[mi],'delay_s':float(t),'amplitude':[float(amp.real),float(amp.imag)],'residual_sha256':digest(x),'refine_seconds':time.perf_counter()-tick,'scans':[]})
                req(oh==digest(np.asarray([dw[i] for i in ifos],dtype='<c16')),'observation mutated'); obs.append(row)
    R.flush(); print('residual rows written; starting scans',flush=True); idx={(a['level'],a['trial']):a for a in obs}
    req(len(idx)==L*N,'observations incomplete'); del waves
    profiles=np.empty((2,2,L,N,G),dtype='<f8'); setups=[]
    for si,w in enumerate('AB'):
        print('scan matrix setup '+w,flush=True)
        tick=time.perf_counter(); sc=env['Scan'](e,w,grid)
        req(sc.B.shape==(G,d) and sc.B.dtype==np.float32,'scan geometry mismatch')
        setups.append({'subspace':w,'seconds':time.perf_counter()-tick,'matrix_bytes':int(sc.B.nbytes)})
        for mi in range(2):
            for lv in range(L):
                for k in range(N):
                    tick=time.perf_counter(); x=R[mi,lv,k]; fit=idx[lv,k]['fits'][mi]; h=digest(x)
                    req(h==fit['residual_sha256'],'residual bytes differ')
                    y=sc.chi(x); req(y.shape==(G,) and np.isfinite(y).all() and np.any(y!=0),'invalid profile')
                    profiles[mi,si,lv,k]=y
                    fit['scans'].append({'subspace':w,'observation_sha256':idx[lv,k]['observation_sha256'],'residual_sha256':h,'profile_sha256':digest(np.asarray(y,dtype='<f8')),'seconds':time.perf_counter()-tick})
        print('scan matrix complete '+w,flush=True)
        del sc; gc.collect()
    R.close(); del R,x; gc.collect(); temp.unlink()
    gen.atomic(work/'profiles.npy',profiles,new=True,array=True)
    gen.atomic(work/'observations.json',{'event':ev,'cohort':c,'scans':EVENT_SCANS,'rows':obs,'setups':setups,'peak_RSS_KiB':sp.peak_kib()},new=True)
    return 0

def launch(gen,mods,line,man,recs,initial,plan,resume,start):
    sp=mods[0]; path=OUT/'state.json'
    if not resume: OUT.mkdir(exist_ok=False)
    req(OUT.is_dir() and not OUT.is_symlink(),'output invalid')
    with (OUT/'runner.lock').open('a+b') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if resume:
            state=gen.read(path); req(state['status']=='D1A_PILOT_PAUSED' and state['active_event'] is None and state['lineage']==line and not (OUT/'PAUSE_REQUEST').exists(),'not a clean resumable checkpoint')
            prior=float(state['active_runner_seconds'])
        else:
            prior=0.; state={'status':'D1A_PILOT_INITIALIZED','lineage':line,'run_id':sha_bytes(gen.canonical(line)),
              'active_event':None,'completed':[],'active_runner_seconds':0.,'blockers':[],'sessions':[],
              'statistical_independence_established':False,'historical_pilot_execution_invoked':True,'qualification_authorized':False,'strain_access':False,'o4c_access':False}
            gen.atomic(path,state,new=True)
        elapsed=lambda:prior+time.monotonic()-start
        req(0<=elapsed()<BUDGET,'scan budget exhausted')
        state['sessions'].append({'started_utc':gen.utc(),'resources':initial,'prior_seconds':prior})
        state['status']='D1A_PILOT_IN_PROGRESS'; gen.atomic(path,state)
        try:
            events=checkpoint_verify(gen,line,man,state)
            for i,ev in enumerate(events[len(state['completed']):],len(state['completed'])):
                if (OUT/'PAUSE_REQUEST').exists(): state['status']='D1A_PILOT_PAUSED'; break
                req(elapsed()<BUDGET,'12 h active budget exhausted')
                rs=resources(sp,line['generation_lineage']['geometry']); rs['worker_rss_limit_KiB']=min(rs['worker_rss_limit_KiB'],PARENT_RSS_LIMIT); c=recs[ev][0]; gg=line['grid'][c]
                work=OUT/'events'/ev; work.mkdir(parents=True,exist_ok=False)
                gen.atomic(work/'job.json',{'event':ev,'cohort':c,'event_index':gg['events'].index(ev),'grid':gg,'plan':str(plan)},new=True)
                state['active_event']=ev; state['active_runner_seconds']=elapsed(); gen.atomic(path,state)
                tick=time.monotonic()
                with (work/'worker.log').open('xb') as log:
                    p=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),'--worker',str(work/'job.json')],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                    try:
                        while p.poll() is None:
                            req(elapsed()<BUDGET,'12 h active budget exhausted')
                            rss=sp.rss_kib(p.pid); req(rss<=rs['worker_rss_limit_KiB'],f'worker RSS limit exceeded: {rss} > {rs["worker_rss_limit_KiB"]} KiB')
                            time.sleep(.5)
                        req(p.returncode==0,'worker failed; see '+str(work/'worker.log'))
                    finally:
                        if p.poll() is None:
                            os.killpg(p.pid,signal.SIGKILL); p.wait()
                _,r=validate_event(gen,work,c,gg,man); req(r['peak_RSS_KiB']<=rs['worker_rss_limit_KiB'],'worker peak RSS exceeded')
                state['completed'].append(r); state['active_event']=None; state['active_runner_seconds']=elapsed(); gen.atomic(path,state)
                print(json.dumps({'event_complete':ev,'events':i+1,'scans':(i+1)*EVENT_SCANS,'event_seconds':time.monotonic()-tick,'active_hours':elapsed()/3600}),flush=True)
            else:
                req(len(state['completed'])==44 and sum(a['scans'] for a in state['completed'])==TOTAL,'incomplete scan count')
                results={}; artifacts={}
                for c in COHORTS:
                    gg=line['grid'][c]; tot=np.zeros((2,2,L,N,G),dtype='<f8')
                    for ev in gg['events']:
                        v,r=validate_event(gen,OUT/'events'/ev,c,gg,man); req(r==state['completed'][events.index(ev)],'receipt changed before aggregation'); tot+=v
                    res,masks=analyze(tot,gg); results[c]=res
                    for n,v in [('catalog_profiles',tot),*masks.items()]:
                        p=OUT/'catalog'/c/(n+'.npy'); gen.atomic(p,v,new=True,array=True); artifacts[p.relative_to(OUT).as_posix()]=gen.sha(p)
                req(elapsed()<BUDGET,'12 h active budget exhausted during aggregation')
                report={'status':'D1A_HISTORICAL_PILOT_COMPLETE_REVIEW_REQUIRED','run_id':state['run_id'],'lineage':line,'events':state['completed'],'scans':TOTAL,'results':results,'artifact_sha256':artifacts,'disposition':disposition(results),'CP_interpretation':'Conditional binomial reference intervals; IID not established. Not a qualification gate.','statistical_independence_established':False,'historical_pilot_execution_invoked':True,'strain_access':False,'o4c_access':False,'qualification_authorized':False,'active_runner_seconds':elapsed()}
                gen.atomic(OUT/'report.json',report,new=True); req(elapsed()<BUDGET,'12 h active budget exceeded writing report')
                state['report_sha256']=gen.sha(OUT/'report.json'); state['status']=report['status']; state['disposition']=report['disposition']
        except BaseException as ex:
            state['status']='D1A_PILOT_BLOCKED'; state['blockers'].append(f'{type(ex).__name__}: {ex}')
        finally:
            state['active_runner_seconds']=elapsed(); state['updated_utc']=gen.utc(); gen.atomic(path,state)
    print(json.dumps({k:state.get(k) for k in ('status','run_id','active_runner_seconds','active_event','blockers','disposition','report_sha256') }|{'completed_events':len(state['completed']),'completed_scans':len(state['completed'])*EVENT_SCANS},indent=2,allow_nan=False))
    return 0 if state['status'] in ('D1A_PILOT_PAUSED','D1A_HISTORICAL_PILOT_COMPLETE_REVIEW_REQUIRED') else 2


def recovery_self_test(root=None):
    # Audit exact transformation of worker/runner, not a second scientific implementation.
    old=inspect.getsource(v1.worker)
    edits=[("temp=work/'temporary_residuals.npy'","temp=work/'temporary_residuals.raw'"),
        ("R=np.lib.format.open_memmap(temp,mode='w+',dtype='<f8',shape=(2,L,N,d)); obs=[]","R=RowFile(temp,(2,L,N,d)); obs=[]\n    print('residual row I/O start; no mmap',flush=True)"),
        ("    R.flush(); idx=","    R.flush(); print('residual rows written; starting scans',flush=True); idx="),
        ("        tick=time.perf_counter(); sc=env['Scan'](e,w,grid)","        print('scan matrix setup '+w,flush=True)\n        tick=time.perf_counter(); sc=env['Scan'](e,w,grid)"),
        ("        del sc; gc.collect()","        print('scan matrix complete '+w,flush=True)\n        del sc; gc.collect()"),
        ("    del R,x; gc.collect(); temp.unlink()","    R.close(); del R,x; gc.collect(); temp.unlink()")]
    for a,b in edits:
        req(old.count(a)==1,'worker patch match count'); old=old.replace(a,b)
    req(old.strip()==inspect.getsource(worker).strip(),'worker differs beyond approved I/O/logging changes')
    old=inspect.getsource(v1.launch)
    edits=[("rs=resources(sp,line['generation_lineage']['geometry']); c=","rs=resources(sp,line['generation_lineage']['geometry']); rs['worker_rss_limit_KiB']=min(rs['worker_rss_limit_KiB'],PARENT_RSS_LIMIT); c="),
        ("req(sp.rss_kib(p.pid)<=rs['worker_rss_limit_KiB'],'worker RSS limit exceeded')","rss=sp.rss_kib(p.pid); req(rss<=rs['worker_rss_limit_KiB'],f'worker RSS limit exceeded: {rss} > {rs[\"worker_rss_limit_KiB\"]} KiB')")]
    for a,b in edits:
        req(old.count(a)==1,'runner patch match count'); old=old.replace(a,b)
    req(old.strip()==inspect.getsource(launch).strip(),'runner differs beyond RSS ceiling/logging changes')
    with tempfile.TemporaryDirectory() as td:
        td=Path(td); shape=(2,3,4,91); a=np.random.default_rng(42).normal(size=shape).astype('<f8'); a[0,0,0,0]=-0.
        mm=np.lib.format.open_memmap(td/'ref.npy',mode='w+',dtype='<f8',shape=shape)
        rf=RowFile(td/'rows.raw',shape); mat=np.random.default_rng(43).normal(size=(7,shape[-1]))
        for k in reversed(list(np.ndindex(shape[:3]))): mm[k]=a[k]; rf[k]=a[k]
        rf.flush(); mm.flush()
        req((td/'rows.raw').stat().st_size==a.nbytes,'row store size')
        for k in np.ndindex(shape[:3]):
            v=rf[k]; req(digest(v)==digest(mm[k])==digest(a[k]),'row bytes mismatch')
            req(np.array_equal(mat@v,mat@mm[k]),'toy profile bitwise mismatch')
        rf.close(); del mm
        req((td/'rows.raw').read_bytes()==a.tobytes(),'raw row order mismatch')
    print('MEMORY RECOVERY: EXACT WORKER/RUNNER PATCH AND BITWISE ROW/TOY PRODUCT TEST PASS',flush=True)
    return v1.self_test(root)


def main():
    start=time.monotonic(); ap=argparse.ArgumentParser(description=__doc__); m=ap.add_mutually_exclusive_group(required=True)
    for n in ('self-test','precheck','authorize-memory-recovery-only','resume-memory-recovery-only','verify-existing'): m.add_argument('--'+n,action='store_true')
    m.add_argument('--worker',type=Path,help=argparse.SUPPRESS); ap.add_argument('--repo',type=Path); ap.add_argument('--plan',type=Path); ap.add_argument('--historical-source',type=Path); ap.add_argument('--parent-state-sha256')
    a=ap.parse_args()
    if a.self_test: return recovery_self_test(a.historical_source)
    if a.worker: return worker(a.worker)
    req(a.repo and a.plan and a.historical_source is None,'repo and plan required')
    repo=a.repo.resolve(strict=True); plan=a.plan.resolve(strict=True)
    gen,mods,line,man,recs,rr,old,receipt=precheck(repo,plan)
    if a.precheck:
        req(not OUT.exists(),'preserve existing recovery run')
        recovery_self_test((Path.home()/'gw').resolve(strict=True))
        print(json.dumps({'status':'D1A_MEMORY_RECOVERY_PREFLIGHT_PASS_NOT_RUN','freeze_commit':line['freeze_commit'],
            'parent_run_id':PARENT_ID,'parent_state_sha256':receipt['parent_state_sha256'],'parent_status':old['status'],
            'preserved_events':25,'preserved_scans':52000,'next_event':FAILED_EVENT,'remaining_unique_scans':39520,
            'original_elapsed_seconds':PARENT_SECONDS,'remaining_active_budget_seconds':BUDGET-PARENT_SECONDS,
            'resources':rr,'output_root':str(OUT),'statistical_execution_started':False,'qualification_authorized':False,'o4c_access':False,'blockers':[]},indent=2,allow_nan=False)); return 0
    if a.verify_existing:
        v1.OUT=OUT; return v1.verify_existing(gen,line,man)
    req(a.parent_state_sha256==receipt['parent_state_sha256'],'explicit parent state SHA approval required')
    if a.authorize_memory_recovery_only: initialize(gen,line,old,receipt)
    else:
        st=gen.read(OUT/'state.json'); req(st.get('memory_recovery_initialized') is True and st.get('original_run_id')==PARENT_ID,'recovery state missing')
    # Existing verified checkpoint functions reference v1.OUT. Point ONLY the current
    # process at the distinct recovery output after the original read-only audit.
    v1.OUT=OUT
    return launch(gen,mods,line,man,recs,rr,plan,True,start)

if __name__=='__main__': sys.exit(main())
