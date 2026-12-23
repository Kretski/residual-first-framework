#!/usr/bin/env python3
"""Frozen historical-only D1-A diagnostic. Never opens strain or O4c data."""
from __future__ import annotations
import argparse, gc, hashlib, json, math, os, shutil, signal, subprocess, sys, time
from pathlib import Path
from types import SimpleNamespace
import fcntl
sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.stats import beta

PREFIX='scanner/gw/validation/o4c_d1_engineering'
BASE='1e31339'
GEN_COMMIT='edf916ef292db7e6eedb71cafa1a458a66a1ff2e'
GEN_CODE='b693a57e02acc1b72a2ded557d0a22769493a96a5cb796331ac5d9b27e2620a1'
GEN_MANIFEST='a8cc78dbfb1b6161b4685bdf33414dfd1c8a0bba17724c6e63383c900bfdb647'
GEN_ID='6a90b051ca70ae34edcf2bf5faca13b12e69abd52f8def3fef6aa9a58624d0f3'
AUDIT=Path('/mnt/d/research/O4c_Independent_Validation/audit')
GEN= AUDIT/'D1A_generation_v1'
OUT= AUDIT/'D1A_statistical_pilot_v1'
DOC='D1A_STATISTICAL_PILOT_PROTOCOL_v1.0.md'
CONFIG='D1A_STATISTICAL_PILOT_CONFIG_v1.json'
FREEZE='D1A_STATISTICAL_PILOT_FREEZE_v1.sha256'
RECEIPT='audit/D1A_generation_record_v1.json'
TRUTHS=(0.,.5,-.5,1.,-1.,2.,-2.,4.,-4.,8.,-8.)
N=40; L=13; G=321; EVENT_SCANS=2080; TOTAL=91520; BUDGET=43200.
COHORTS=('search','confirm'); FAMS=('XPHM','EOB'); METHODS=('coarse','continuous')
ARMS={'H0':(0,'linear','union'),'J0':(0,'linear','joint'),'H1':(1,'linear','union'),
      'H2':(1,'higher','union'),'J':(1,'higher','joint')}
CONTRASTS=(('H0-U','fresh','H0','fresh'),('H0','fresh','J0','fresh'),
           ('H0','reuse','H0','fresh'),('J','reuse','J','fresh'),
           ('H0','fresh','H1','fresh'),('H1','fresh','H2','fresh'),('H2','fresh','J','fresh'))

def req(ok,msg):
    if not ok: raise RuntimeError(msg)

def sha_bytes(x): return hashlib.sha256(x).hexdigest()
def digest(x): return sha_bytes(np.ascontiguousarray(x).tobytes())
def keys(ci,ei,stage,t,j,d): return [20261220,0xD1A,ci,stage,t,ei,j,d]
def rng(k): return np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence(k)))
def expected_keys(ci,ei,level,j): return [keys(ci,ei,int(level>=11),level if level<11 else 0,j,d) for d in (0,1)]
def expected_pool(level,j): return ('check' if level==11 else 'calibration')+'_'+FAMS[j%2]
def config():
    return {'version':'1.0','parent_generation_run_id':GEN_ID,'parent_manifest_sha256':GEN_MANIFEST,
      'historical_events':44,'cohorts':list(COHORTS),'truths_sigma_cat':list(TRUTHS),'trials':N,
      'check_order':['fresh','reuse'],'grid_points':G,'scan_count':TOTAL,'attempt_budget':1,
      'active_runner_seconds_limit':BUDGET,'master_seed':20261220,'rng':'PCG64DXSM/SeedSequence',
      'rng_key':'[20261220,0xD1A,cohort,stage,truth,event,trial,domain]',
      'arms':{a:list(v) for a,v in ARMS.items()},'contrasts':[list(v) for v in CONTRASTS],
      'unpair_B_offset':20,'min_quantile':.9,'edge_high_count':20,'edge_low_count':4,
      'coverage_floor_count':32,'material_count':6,'large_count':12,
      'generation_allowed':False,'strain_access':False,'o4c_access':False,'qualification_authorized':False}

def support():
    here=Path(__file__).resolve().parent
    p=here/'d1a_generation_v1.py'
    req(p.is_file() and sha_bytes(p.read_bytes())==GEN_CODE,'generation code hash mismatch')
    import d1a_generation_v1 as gen
    req(Path(gen.__file__).resolve()==p,'generation import mismatch')
    return gen

def grids(recs,root,q,pm):
    out={}
    for c in COHORTS:
        events=[ev for ev,(coh,_) in recs.items() if coh==c]
        sig=np.array([q.verified_metadata(root,recs[ev][1],pm)[1]['sigma_lin'] for ev in events],dtype=float)
        req(len(sig)==(24 if c=='search' else 20) and np.isfinite(sig).all() and (sig>0).all(),'invalid cohort sigma')
        grid=np.round(np.arange(-8.,8.+1e-9,.05),6)*sig.min()
        sc=1/np.sqrt(np.sum(1/sig**2)); nominal=np.asarray(TRUTHS)*sc
        ti=[int(np.argmin(np.abs(grid-x))) for x in nominal]
        req(len(grid)==G and np.isfinite(grid).all() and (np.diff(grid)>0).all() and grid[160]==0 and len(set(ti))==11 and all(0<t<G-1 for t in ti) and ti[0]==160,'grid or truth invalid')
        out[c]={'events':events,'sigma_cat':float(sc),'sigma_lin':sig.tolist(),'grid':grid.tolist(),'truth_indices':ti,'snapped_truths':grid[ti].tolist()}
    return out

def resources(sp,geo):
    free={str(p):shutil.disk_usage(p).free for p in (Path('/mnt/c'),Path('/mnt/d'),Path('/tmp'))}
    m=sp.meminfo(); largest=max(2*math.prod(v['shape']) for v in geo.values())
    # file-backed residuals: 2 methods x 520 observations x real/imag stack x 8 bytes
    temp=2*L*N*largest*8
    persistent=TOTAL*G*8+512*2**20
    req(free['/mnt/c']>=8*2**30 and free['/tmp']>=2*2**30,'host/WSL disk reserve')
    req(free['/mnt/d']>=temp+persistent+3*2**30,'D disk transient plus output reserve insufficient')
    lim=int(.8*min(m['MemAvailable_KiB'],m['MemTotal_KiB']))
    req(lim>=4*2**20,'less than 4 GiB safe worker RSS budget')
    return {'free_bytes':free,'memory':m,'worker_rss_limit_KiB':lim,'largest_residual_temp_bytes':temp,'persistent_planning_bytes':persistent}

def preflight(repo,plan):
    gen=support(); root=(Path.home()/'gw').resolve(strict=True); pe=(Path.home()/'gwdata/pe').resolve(strict=True)
    req(Path(__file__).resolve().parent==(repo/PREFIX/'code').resolve(),'run committed code only')
    # Full generation provenance and readback, not waveform regeneration.
    gl,recs,known,mods=gen.verify_inputs(repo,root,pe,plan)
    sp,_,_,rd,q,pm=mods; head=gl['freeze_commit']
    gen.git(repo,'merge-base','--is-ancestor',BASE,head)
    gen.git(repo,'merge-base','--is-ancestor',GEN_COMMIT,head)
    files=[f'code/{Path(__file__).name}',DOC,CONFIG]
    for x in files+[FREEZE]:
        req((repo/PREFIX/x).read_bytes()==gen.git(repo,'show',f'HEAD:{PREFIX}/{x}'),'pilot freeze bytes mismatch: '+x)
    req((repo/PREFIX/FREEZE).read_text().splitlines()==[gen.sha(repo/PREFIX/x)+'  '+x for x in files],'pilot freeze checksum mismatch')
    req(gen.read(repo/PREFIX/CONFIG)==config(),'pilot config mismatch')
    receipt_bytes=gen.git(repo,'show',f'{BASE}:{PREFIX}/{RECEIPT}')
    req(receipt_bytes==gen.git(repo,'show',f'HEAD:{PREFIX}/{RECEIPT}'),'generation receipt changed')
    receipt=json.loads(receipt_bytes)
    req(not GEN.is_symlink() and GEN.resolve(strict=True)==GEN,'generation root invalid')
    req(not OUT.is_symlink() and OUT.parent.resolve(strict=True)==OUT.parent,'pilot root invalid')
    req(gen.sha(GEN/'manifest.json')==GEN_MANIFEST==receipt['manifest_sha256'] and gen.sha(GEN/'state.json')==receipt['state_sha256'],'generation receipt hash mismatch')
    req(receipt['status']=='D1A_GENERATION_VERIFIED' and receipt['run_id']==GEN_ID and receipt['freeze_commit']==GEN_COMMIT and receipt['scientific_execution_authorized'] is False and receipt['o4c_access'] is False,'generation receipt invalid')
    state=gen.read(GEN/'state.json'); man=gen.read(GEN/'manifest.json')
    req(state['status']=='D1A_GENERATION_COMPLETE_REVIEW_REQUIRED' and state['active_attempt'] is None and not state['blockers'] and state['manifest_sha256']==GEN_MANIFEST,'generation state invalid')
    orig={**gl,'freeze_commit':GEN_COMMIT}
    req(state['lineage']==man['lineage']==orig and state['run_id']==man['run_id']==gen.sha_bytes(gen.canonical(orig))==GEN_ID,'generation lineage mismatch')
    req(0<=man['active_runner_seconds']<=gen.MAX_S and 0<=state['active_runner_seconds']<=gen.MAX_S,'generation budget mismatch')
    actual=gen.finalize(GEN,recs,known,orig,sp)
    req(actual=={k:v for k,v in man.items() if k not in ('run_id','active_runner_seconds')},'manifest readback mismatch')
    req(receipt['verification']['status']=='D1A_GENERATION_MANIFEST_REVERIFIED' and receipt['verification']['manifest_sha256']==GEN_MANIFEST and receipt['verification']['exact_overlap_count']==0,'verification receipt invalid')
    req(actual['summary']['accepted']==3520 and actual['exact_overlap_count']==0 and actual['statistical_independence_established'] is False,'generation count/disjointness mismatch')
    geo=orig['geometry']; gg=grids(recs,root,q,pm)
    rr=resources(sp,geo)
    line={'freeze_commit':head,'pilot_file_hashes':{x:gen.sha(repo/PREFIX/x) for x in files+[FREEZE]},
      'generation_manifest_sha256':GEN_MANIFEST,'generation_receipt_sha256':sha_bytes(receipt_bytes),'generation_state_sha256':receipt['state_sha256'],
      'generation_lineage':orig,'grid':gg,'config':config()}
    return gen,mods,line,man,recs,rr

def pool_table(man,ev):
    rows=[a for a in man['journal'] if a['event']==ev and a['status']=='ACCEPTED']
    tab={p:sorted([a for a in rows if a['pool']==p],key=lambda a:a['candidate']) for p in ('calibration_XPHM','calibration_EOB','check_XPHM','check_EOB')}
    req(len(rows)==80 and all(len(v)==20 for v in tab.values()),'pool shape')
    return tab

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
    temp=work/'temporary_residuals.npy'; req(not temp.exists(),'residual temp exists')
    R=np.lib.format.open_memmap(temp,mode='w+',dtype='<f8',shape=(2,L,N,d)); obs=[]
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
    R.flush(); idx={(a['level'],a['trial']):a for a in obs}
    req(len(idx)==L*N,'observations incomplete'); del waves
    profiles=np.empty((2,2,L,N,G),dtype='<f8'); setups=[]
    for si,w in enumerate('AB'):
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
        del sc; gc.collect()
    del R,x; gc.collect(); temp.unlink()
    gen.atomic(work/'profiles.npy',profiles,new=True,array=True)
    gen.atomic(work/'observations.json',{'event':ev,'cohort':c,'scans':EVENT_SCANS,'rows':obs,'setups':setups,'peak_RSS_KiB':sp.peak_kib()},new=True)
    return 0

def validate_event(gen,work,c,gg,man):
    p=work/'profiles.npy'; o=gen.read(work/'observations.json'); ev=work.name
    req(o['event']==ev and o['cohort']==c and o['scans']==EVENT_SCANS,'event receipt mismatch')
    v=np.load(p,allow_pickle=False); req(v.shape==(2,2,L,N,G) and v.dtype==np.dtype('<f8') and np.isfinite(v).all(),'event profile shape')
    tab=pool_table(man,ev); ci=COHORTS.index(c); ei=gg['events'].index(ev)
    rows={(a['level'],a['trial']):a for a in o['rows']}; req(len(o['rows'])==len(rows)==L*N,'event observation count')
    ti=gg['truth_indices']; grid=gg['grid']; streamset=set()
    for lv in range(L):
        for k in range(N):
            a=rows[lv,k]; pool=expected_pool(lv,k); w=tab[pool][k//2]; kk=expected_keys(ci,ei,lv,k)
            req(a['rng_keys']==kk and a['pool']==pool and all(a[x]==w[x] for x in ('candidate','waveform_sha256','parameter_sha256')),'trial ledger mismatch')
            t=ti[lv] if lv<11 else ti[0]; req(a['truth_index']==t and a['lambda']==grid[t],'truth mismatch')
            for key in ('gaussian_sha256','calibration_sha256','observation_sha256'):
                req(isinstance(a[key],str) and len(a[key])==64,'observation hash missing')
            if lv!=12:
                for key in kk:
                    req(tuple(key) not in streamset,'duplicate RNG key'); streamset.add(tuple(key))
            else:
                b=rows[11,k]; req(all(a[x]==b[x] for x in ('rng_keys','gaussian_sha256','calibration_sha256')) and a['waveform_sha256']!=b['waveform_sha256'],'paired check mismatch')
                req(a['waveform_sha256']==rows[0,k]['waveform_sha256'],'reuse identity mismatch')
            req(len(a['fits'])==2,'missing fit')
            for mi,f in enumerate(a['fits']):
                req(f['method']==METHODS[mi] and len(f['scans'])==2 and f['refine_seconds']>=0 and np.isfinite([f['delay_s'],*f['amplitude'],f['refine_seconds']]).all(),'fit provenance')
                for si,s in enumerate(f['scans']):
                    y=v[mi,si,lv,k]
                    req(s['subspace']=='AB'[si] and s['observation_sha256']==a['observation_sha256'] and s['residual_sha256']==f['residual_sha256'] and s['profile_sha256']==digest(y) and np.any(y!=0) and math.isfinite(s['seconds']) and s['seconds']>=0,'profile readback mismatch')
    req(len(streamset)==12*N*2 and len({rows[lv,k]['gaussian_sha256'] for lv in range(12) for k in range(N)})==12*N,'RNG count or Gaussian realization mismatch')
    return v,{'event':ev,'cohort':c,'profiles_sha256':gen.sha(p),'observations_sha256':gen.sha(work/'observations.json'),'scans':EVENT_SCANS,'rng_keys':len(streamset),'peak_RSS_KiB':o['peak_RSS_KiB']}

def cp(k,n):
    return [0. if k==0 else float(beta.ppf(.025,k,n-k+1)),1. if k==n else float(beta.ppf(.975,k+1,n-k))]

def flags(mask,t):
    m=np.asarray(mask,dtype=bool); req(m.shape==(N,G),'mask shape')
    empty=~m.any(axis=1); segments=m[:,0].astype(int)+np.sum(~m[:,:-1]&m[:,1:],axis=1)
    return {'truth':m[:,t],'zero':m[:,160],'left':m[:,0],'right':m[:,-1],'edge':m[:,0]|m[:,-1],
      'empty':empty,'connected':segments==1,'disconnected':segments>1}

def describe(mask,grid,t):
    f=flags(mask,t); groups={}
    for name,ids in [('all',np.arange(N)),('XPHM',np.arange(0,N,2)),('EOB',np.arange(1,N,2))]:
        n=len(ids); prop={}
        for k,x in f.items():
            count=int(x[ids].sum()); prop[k]={'count':count,'n':n,'rate':count/n,'CP95_reference':cp(count,n)}
        occ=mask[ids].sum(axis=1); prop['occupancy']={'mean_grid_fraction':float(occ.mean()/G),'median_grid_fraction':float(np.median(occ)/G)}
        groups[name]=prop
    ext=[]
    for r in mask:
        ids=np.flatnonzero(r); ext.append(None if not len(ids) else [float(grid[ids[0]]),float(grid[ids[-1]])])
    return {'groups':groups,'per_trial':{**{k:v.tolist() for k,v in f.items()},'occupancy_points':mask.sum(axis=1).tolist(),'extent':ext}}

def interp(ti,ct):
    order=np.argsort(ti); return np.interp(np.arange(G),np.asarray(ti)[order],np.asarray(ct)[order])

def arm_masks(q,ti,method,style):
    # q shape (2 subspaces,13 levels,40 trials,321 grid), normalized after catalog sum.
    a,b=q[0],q[1]; jj=np.minimum(a,b)
    def band(x):
        vals=np.asarray([x[h,:,t] for h,t in enumerate(ti)])
        return interp(ti,np.quantile(vals,.90,axis=1,method=method))
    ba,bb=band(a),band(b); ma=a<=ba; mb=b<=bb
    if style=='union': return ma|mb,ma,mb,{'A':ba,'B':bb}
    bj=band(jj); return jj<=bj,ma,mb,{'A_diagnostic_marginal':ba,'B_diagnostic_marginal':bb,'J':bj}

def contrast(a,b):
    ans={}
    for name,ids in [('all',np.arange(N)),('XPHM',np.arange(0,N,2)),('EOB',np.arange(1,N,2))]:
        x,y=a[ids],b[ids]; u=int((x&~y).sum()); v=int((~x&y).sum()); n=len(ids)
        ans[name]={'first_only':u,'second_only':v,'discordant':u+v,'n':n,'first_minus_second':(u-v)/n}
    n=abs(ans['all']['first_only']-ans['all']['second_only']); ans['screening_band']='large' if n>=12 else 'material' if n>=6 else 'unresolved'
    return ans

def analyze(tot,gg):
    grid=np.array(gg['grid']); ti=gg['truth_indices']; q=tot-tot.min(axis=-1,keepdims=True)
    req(q.shape==(2,2,L,N,G) and np.isfinite(q).all() and (q>=0).all(),'catalog profiles invalid')
    masks={}; thresholds={}; summaries={}; saved={}
    for arm,(mi,m,style) in ARMS.items():
        m0,ma,mb,b=arm_masks(q[mi],ti,m,style); masks[arm]=m0; thresholds[arm]={k:v.tolist() for k,v in b.items()}
        saved[arm+'_primary']=m0; saved[arm+'_A_marginal']=ma; saved[arm+'_B_marginal']=mb
        summaries[arm]={}
        for lv in range(L):
            name=f'calibration_{lv:02d}' if lv<11 else ('fresh' if lv==11 else 'reuse'); t=ti[lv] if lv<11 else ti[0]
            summaries[arm][name]={'primary':describe(m0[lv],grid,t),'A_marginal':describe(ma[lv],grid,t),'B_marginal':describe(mb[lv],grid,t)}
    # Unpaired B proxy only at fresh null, same family, exactly same H0 thresholds.
    a=saved['H0_A_marginal'][11]; b=saved['H0_B_marginal'][11,(np.arange(N)+20)%N]; uu=a|b
    saved['H0-U_fresh_primary']=uu; saved['H0-U_fresh_A_marginal']=a; saved['H0-U_fresh_B_marginal']=b
    summaries['H0-U']={'fresh':{'primary':describe(uu,grid,ti[0]),'A_marginal':describe(a,grid,ti[0]),'B_marginal':describe(b,grid,ti[0])}}
    def pick(arm,check): return uu if arm=='H0-U' else masks[arm][11 if check=='fresh' else 12]
    contrasts=[]
    for a,a1,b,b1 in CONTRASTS:
        x=flags(pick(a,a1),ti[0]); y=flags(pick(b,b1),ti[0]); contrasts.append({'first':a+' '+a1,'second':b+' '+b1,'edge':contrast(x['edge'],y['edge']),'truth_inclusion':contrast(x['truth'],y['truth'])})
    return {'arms':summaries,'thresholds':thresholds,'contrasts':contrasts},saved

def disposition(results):
    counts={}
    for c,r in results.items():
        counts[c]={}
        for a in ('H0','J'):
            x=r['arms'][a]['fresh']['primary']['groups']['all']; edge=x['edge']['count']; cover=x['truth']['count']
            counts[c][a]={'edge':edge,'coverage':cover,'edge_band':'high' if edge>=20 else 'low' if edge<=4 else 'intermediate'}
    jj=[counts[c]['J'] for c in COHORTS]
    status=('FURTHER_WORK_NO_D1B' if any(r['edge']>=20 or r['coverage']<32 for r in jj) else
            'MAY_PROPOSE_SEPARATE_D1B_NOT_QUALIFIED' if all(r['edge']<=4 and r['coverage']>=32 for r in jj) else 'UNRESOLVED_NO_AUTOMATIC_CONTINUATION')
    return {'decision':status,'counts':counts,'historical_verdict_changed':False,'method_qualified':False,'o4c_access_authorized':False}

def checkpoint_verify(gen,line,man,state):
    done=state['completed']; events=[ev for c in COHORTS for ev in line['grid'][c]['events']]
    req([x['event'] for x in done]==events[:len(done)],'non-prefix checkpoint')
    actual={p.name for p in (OUT/'events').iterdir()} if (OUT/'events').exists() else set()
    req(actual==set(events[:len(done)]),'incomplete or unexpected event directory')
    for a in done:
        _,r=validate_event(gen,OUT/'events'/a['event'],a['cohort'],line['grid'][a['cohort']],man)
        req(r==a,'checkpoint receipt changed')
    return events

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
                rs=resources(sp,line['generation_lineage']['geometry']); c=recs[ev][0]; gg=line['grid'][c]
                work=OUT/'events'/ev; work.mkdir(parents=True,exist_ok=False)
                gen.atomic(work/'job.json',{'event':ev,'cohort':c,'event_index':gg['events'].index(ev),'grid':gg,'plan':str(plan)},new=True)
                state['active_event']=ev; state['active_runner_seconds']=elapsed(); gen.atomic(path,state)
                tick=time.monotonic()
                with (work/'worker.log').open('xb') as log:
                    p=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),'--worker',str(work/'job.json')],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                    try:
                        while p.poll() is None:
                            req(elapsed()<BUDGET,'12 h active budget exhausted')
                            req(sp.rss_kib(p.pid)<=rs['worker_rss_limit_KiB'],'worker RSS limit exceeded')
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


def self_test(root=None):
    # Toy deterministic array tests, not historical PE/strain or pilot RNG outputs.
    g=np.linspace(-8,8,G); ti=[160,170,150,180,140,200,120,240,80,300,20]; gg={'grid':g.tolist(),'truth_indices':ti}
    t=np.zeros((2,2,L,N,G)); ref=np.random.default_rng(42)
    for lv in range(L):
        for j in range(N):
            for m in range(2):
                for s in range(2):
                    t[m,s,lv,j]=(g-g[ti[lv] if lv<11 else ti[0]]+ref.normal())**2
    rs,saved=analyze(t,gg); req(set(rs['arms'])==set(ARMS)|{'H0-U'} and len(rs['contrasts'])==7,'arm count')
    req(np.array_equal(saved['H0-U_fresh_primary'],saved['H0_A_marginal'][11]|saved['H0_B_marginal'][11,(np.arange(N)+20)%N]),'unpair test')
    req(np.array_equal(saved['H0_primary'],saved['H0_A_marginal']|saved['H0_B_marginal']),'union test')
    q=t-t.min(axis=-1,keepdims=True); jj=np.minimum(q[1,0],q[1,1]); jb=np.asarray(rs['thresholds']['J']['J']); req(np.array_equal(saved['J_primary'],jj<=jb),'joint test')
    req(np.all(np.asarray(rs['thresholds']['H2']['A'])>=np.asarray(rs['thresholds']['H1']['A'])),'higher quantile ordering')
    m=np.zeros((N,G),bool); m[0,[0,160,320]]=True; f=flags(m,160); req(f['disconnected'][0] and f['edge'][0] and f['empty'][1] and f['truth'][0],'mask flags')
    req(abs(1-.05**(1/40)-.0721575)<1e-6 and cp(0,40)[0]==0 and cp(40,40)[1]==1,'binomial boundaries')
    ss={tuple(k) for ci,n in enumerate((24,20)) for ei in range(n) for lv in range(12) for j in range(N) for k in expected_keys(ci,ei,lv,j)}
    req(len(ss)==44*12*N*2 and all(expected_keys(0,0,11,j)==expected_keys(0,0,12,j) for j in range(N)),'RNG enumeration')
    req(TOTAL==44*L*N*2*2 and all(expected_pool(11,j)!=expected_pool(12,j) for j in range(N)),'budget/pool mapping')
    if root is not None:
        # Same frozen source definitions as the prior engineering parity check.
        gen=support(); sp,_,_,rd,_,pm=gen.support(); pm.source_chain(root)
        sp.self_test(root)
        # Explicit historical interpolation and scan parity on toy fixture.
        fn=sp.extract(root/'module3_run.py',{'crit_interp'},{'np':np})['crit_interp']; z=np.arange(11.)
        req(np.array_equal(interp(ti,z),fn(g,ti,z)),'historical interpolation parity')
        # Compare historical chunked scan to direct dense float64 multiplication.
        env=sp.extract(root/'module1_event.py',{'Network','exact_signal','ProfileScan'},{'np':np})
        scs=sp.extract(root/'module3_run.py',{'Scan','fast_refine'},{'np':np,'me':SimpleNamespace(**env)})
        fb=np.arange(20.,32.); net=env['Network'](fb,np.ones(len(fb),bool),['H1'],{'H1':np.ones(len(fb))*4})
        href={'H1':np.exp(1j*fb/10)}; est=SimpleNamespace(Q=np.ones((2*len(fb),1))/np.sqrt(2*len(fb)),_cinv=lambda x:x)
        e={'A':est,'K':1.,'href':href,'net':net,'fb':fb}; sc=scs['Scan'](e,'A',np.linspace(-1.e-6,1.e-6,G))
        hw={'H1':href['H1']*net.sw['H1']}; dw={'H1':hw['H1']*(1+.1*np.sin(fb))*np.exp(-2j*np.pi*fb*17e-6)}
        rw,ts,amp=rd.original_refine(root)(dw,hw,fb); r=np.concatenate([rw['H1'].real,rw['H1'].imag]); pr=r-sc.Q@(sc.Q.T@r)
        req(np.allclose(sc.chi(r),-2*sc.B.astype(float)@pr+sc.g,rtol=1e-12,atol=1e-12),'historical scan parity')
        ts_grid=np.arange(-2000,2001)*5e-5; zz=np.exp(2j*np.pi*ts_grid[:,None]*fb)@(np.conj(hw['H1'])*dw['H1']); ii=int(np.argmax(np.abs(zz)))
        req(abs(ts-ts_grid[ii])<1e-12 and abs(amp-zz[ii]/np.vdot(hw['H1'],hw['H1']))<1e-10,'historical coarse direct-grid parity')
        print('HISTORICAL SOURCE TOY PARITY: PASS')
    print('SYNTHETIC MASK, QUANTILE, JOINT, RNG, COUNT AND CONTRAST SELF-TEST: PASS')
    return 0


def verify_existing(gen,line,man):
    state=gen.read(OUT/'state.json'); req(state['status']=='D1A_HISTORICAL_PILOT_COMPLETE_REVIEW_REQUIRED' and state['active_event'] is None and not state['blockers'] and state['lineage']==line and 0<=state['active_runner_seconds']<=BUDGET,'pilot state not complete')
    req(gen.sha(OUT/'report.json')==state['report_sha256'],'report file changed')
    events=checkpoint_verify(gen,line,man,state); req(len(state['completed'])==44,'checkpoint incomplete')
    report=gen.read(OUT/'report.json'); req(report['status']==state['status'] and report['run_id']==state['run_id']==sha_bytes(gen.canonical(line)) and report['lineage']==line and report['events']==state['completed'] and report['scans']==TOTAL,'report lineage mismatch')
    results={}; artifacts={}
    for c in COHORTS:
        gg=line['grid'][c]; tot=np.zeros((2,2,L,N,G),dtype='<f8')
        for ev in gg['events']:
            v,r=validate_event(gen,OUT/'events'/ev,c,gg,man); req(r==state['completed'][events.index(ev)],'event changed'); tot+=v
        res,masks=analyze(tot,gg); results[c]=res
        for n,v in [('catalog_profiles',tot),*masks.items()]:
            p=OUT/'catalog'/c/(n+'.npy'); req(np.array_equal(np.load(p,allow_pickle=False),v),'catalog readback mismatch'); artifacts[p.relative_to(OUT).as_posix()]=gen.sha(p)
    req(results==report['results'] and artifacts==report['artifact_sha256'] and disposition(results)==report['disposition']==state['disposition'],'report does not reproduce')
    print(json.dumps({'status':'D1A_PILOT_REPORT_REVERIFIED','report_sha256':state['report_sha256'],'run_id':state['run_id'],'scans':TOTAL,'disposition':report['disposition'],'o4c_access':False,'qualification_authorized':False},indent=2)); return 0


def main():
    start=time.monotonic(); ap=argparse.ArgumentParser(description=__doc__); m=ap.add_mutually_exclusive_group(required=True)
    for name in ('self-test','precheck','authorize-historical-pilot-only','resume-historical-pilot-only','verify-existing'): m.add_argument('--'+name,action='store_true')
    m.add_argument('--worker',type=Path,help=argparse.SUPPRESS); ap.add_argument('--repo',type=Path); ap.add_argument('--plan',type=Path); ap.add_argument('--historical-source',type=Path)
    a=ap.parse_args()
    if a.self_test: return self_test(a.historical_source)
    if a.worker: return worker(a.worker)
    req(a.repo and a.plan and a.historical_source is None,'repo and plan required; historical source only for toy test')
    repo=a.repo.resolve(strict=True); plan=a.plan.resolve(strict=True)
    gen,mods,line,man,recs,rr=preflight(repo,plan)
    if a.verify_existing: return verify_existing(gen,line,man)
    if a.precheck:
        req(not OUT.exists(),'preserve existing run')
        self_test((Path.home()/'gw').resolve(strict=True))
        print(json.dumps({'status':'D1A_PILOT_PREFLIGHT_PASS_NOT_RUN','freeze_commit':line['freeze_commit'],'pilot_file_hashes':line['pilot_file_hashes'],'generation_manifest_sha256':GEN_MANIFEST,'events':44,'waveforms':3520,'scans':TOTAL,'resources':rr,'scan_planning_estimate_hours':line['generation_lineage']['scan_estimate_hours_conditional'],'active_budget_hours':12,'output_root':str(OUT),'statistical_execution_started':False,'qualification_authorized':False,'o4c_access':False,'blockers':[]},indent=2,allow_nan=False)); return 0
    return launch(gen,mods,line,man,recs,rr,plan,a.resume_historical_pilot_only,start)

if __name__=='__main__': sys.exit(main())
