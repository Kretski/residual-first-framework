#!/usr/bin/env python3
"""W1-N POST04 final historical-only diagnostic. v0.3 + frozen v0.4 arithmetic.

One attempt, no resume/retry, exact 44 W0 pairs, no waveform model calls,
noise, strain data or O4c. The pinned v2 stream64 is imported unchanged.
Report c, tau, D and complete numerical minimum set; no physical inference.
Local plateaus: greedily partition adjacent intervals [c-tau,c+tau] into
maximal groups with nonempty COMMON intersection; an interior group is a
resolved local minimum only if its maximum upper endpoint is below the
lower endpoints of both immediate exterior flanks. One-sided endpoint
comparisons and unresolved ties are reported separately. Nearest local
minimum uses minimum distance in grid indices, retaining all ties.
Curvature uses h and 2h, both positive and resolved, ratio [0.8,1.25].
Taylor sums for every sampled grid index are computed once per event so
both event and catalogue minima can be reported without another scan.
No additional decision thresholds. Resource caps 7200s total (including
launch preflight), 300s per event, 6660550 KiB or 80% initial/current
available WSL memory, whichever is smaller at launch/event start.
Actual worker peak is additionally checked. Persistent payload 64 MiB
budget; no dense grid-by-network scan arrays, one worker and arm at a time.
Programme closes in all outcomes. NO D1B, NO O4c, no physical Lambda limit.
"""
from __future__ import annotations
import argparse, gc, hashlib, importlib.util, json, math, os, resource, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
os.environ['PYTHONDONTWRITEBYTECODE']='1'
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
BASE='scanner/gw/validation/o4c_d1_engineering/'
AUDIT=Path('/mnt/d/research/O4c_Independent_Validation/audit')
W0=AUDIT/'W0_POST03_v1'; OUT=AUDIT/'D1A_POST04_W1N_v1'
HIST='a6486bd4fc2047224cf193773a021ee8cb005ba1'
W0_FREEZE='5563ccf210eafe8c5e480dd3f226dc52092a742d'
V2_SHA='4bf5360bfd64cf31ee7d7928a2812fec6547c9a43dc048c4cc4a9160da605b24'
READY_SHA='e4a883ca4a35699ef0b71f198b0ee571abbf6c4afda1af7a8fecd383cbcccf37'
W0_CODE='ae25e8fa652b67a22111911b43065b20b343d9bb55decb838f262e65f6538ce0'
READY_REL=BASE+'audit/W1N_POST04_readiness_v2/W1N_POST04_READINESS_v2.json'
RUN_REL=BASE+'code/w1n_post04_exact_phase_v1.py'
V2_REL=BASE+'code/w1n_post04_readiness_v2.py'
W0_REL=BASE+'code/w0_post03_v1.py'
N=321; Z=160; COUNTS={'search':24,'confirm':20}
FAMS=('XPHM','EOB'); ARMS=('A','B')
EPS=2.**-52
BUDGET=7200.; EVENT_BUDGET=300.; RSS_CAP=6660550; PAYLOAD=64*2**20
LO='LOW_GAIN_ON_GRID'; HI='APPRECIABLE_ON_GRID'; UN='NUMERICALLY_UNRESOLVED'
RECEIPTS={'W0A_ROSTER.json':'6df8c46aea1133c5ed212fd312eff026d2b30b8dd0df4bdc2dafca6396679893',
          'W0G_MANIFEST.json':'e17d0784fc03ce870a921d5d74608bcfdf7aa216699a03543ffe7dff41917860',
          'W0_REPORT.json':'3fa5d2eaff251a4bfbfff11f9f31ec10a16acfb09006cc44231b236102bb0f8a'}
def req(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def load_module(p,h,name):
    req(sha(p.read_bytes())==h,'module hash '+name)
    spec=importlib.util.spec_from_file_location(name,p); m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m
def modules(repo):
    w=load_module(repo/W0_REL,W0_CODE,'w0_frozen')
    v=load_module(repo/V2_REL,V2_SHA,'w1n_frozen_float64')
    return w,v
def tg(v,repo,*args): return v.textgit(repo,*args)
def pinned_git(v,repo,rev,p,h):
    return v.pinned(v.git(repo,'show',rev+':'+p),h,p)
def sources(v,repo,head):
    return {k:v.pinned(v.normbytes(v.git(repo,'show',(HIST+':scanner/gw/' if k!='d1a_readiness_v1.py' else head+':'+BASE+'code/')+k)),h,k) for k,h in v.HASHES.items()}
def freeze(repo,w,v,script_hash,expected_head=None,clean=True):
    req(Path(__file__).resolve()==repo/RUN_REL,'run committed exact script only')
    req(sha(Path(__file__).read_bytes())==script_hash,'runner SHA mismatch')
    head=tg(v,repo,'rev-parse','HEAD')
    if expected_head: req(head==expected_head,'freeze commit changed')
    req(tg(v,repo,'branch','--show-current')=='o4c-d1-engineering','wrong branch')
    if clean: req(not tg(v,repo,'status','--porcelain'),'repository dirty')
    req(tg(v,repo,'rev-parse','v3.0-stopped-0-edge^{commit}')==HIST,'historical tag changed')
    w0head=tg(v,repo,'rev-parse','44ca76e^{commit}')
    req(tg(v,repo,'rev-parse',w0head+'^')==W0_FREEZE,'W0 closure parent')
    ready=json.loads(pinned_git(v,repo,head,READY_REL,READY_SHA))
    w.filehash(AUDIT/'W1N_POST04_READINESS_v2.json',READY_SHA)
    req(ready['status']=='W1N_READINESS_PASS_REVIEW_REQUIRED' and ready['script_sha256']==V2_SHA and ready['closure_commit']==w0head,'readiness status/lineage')
    req(ready['historical_profiles_evaluated']==0 and ready['historical_attempt_consumed'] is False and ready['scientific_execution_authorized'] is False and ready['o4c_access'] is False and not ready['blockers'],'readiness scope')
    ss=ready['stress_summary']; req(ss['planned']==216 and ss['passed']==162 and ss['norm_matched_infeasible']==54 and ss['failed']==0 and ss['precision_warnings']==0,'readiness counts')
    req(ready['fixture_identity_verified'] is True and ready['synthetic_resource_test']['peak_process_RSS_KiB']<=RSS_CAP,'readiness fixture/resource')
    parent=ready['freeze_commit']; req(tg(v,repo,'rev-parse',head+'^')==parent,'scientific freeze parent')
    req(tg(v,repo,'rev-parse',parent+'^')==w0head,'readiness parent')
    req(set(tg(v,repo,'diff','--name-only',parent,head).splitlines())=={READY_REL,RUN_REL},'unexpected scientific freeze diff')
    req(set(tg(v,repo,'diff','--name-only',w0head,parent).splitlines())=={*(v.R1_DIR+k for k in v.R1_FILES),V2_REL},'unexpected readiness freeze diff')
    for k,h in v.R1_FILES.items(): pinned_git(v,repo,parent,v.R1_DIR+k,h)
    pinned_git(v,repo,head,V2_REL,V2_SHA); pinned_git(v,repo,head,W0_REL,W0_CODE); pinned_git(v,repo,head,RUN_REL,script_hash)
    data={}
    for k,h in RECEIPTS.items():
        b=pinned_git(v,repo,w0head,BASE+'audit/W0_POST03_v1/'+k,h)
        req(v.git(repo,'show',head+':'+BASE+'audit/W0_POST03_v1/'+k)==b,'W0 archive changed')
        req(w.filehash(W0/k,h).read_bytes()==b,'external W0 differs')
        data[k]=json.loads(b)
    ro,man,wr=(data[k] for k in RECEIPTS)
    req(ro['lineage']==man['lineage']==wr['lineage'],'W0 lineage mismatch')
    line=man['lineage']; req(line['freeze_commit']==W0_FREEZE,'W0 freeze mismatch')
    req(man['status']=='W0G_PAIRS_SEALED_REVIEW_REQUIRED' and man['available_pairs']==44 and man['logical_jobs']==88 and man['internal_model_calls']==90 and man['roster_sha256']==RECEIPTS['W0A_ROSTER.json'],'W0 pair seal')
    req(wr['status']=='W0B_COMPLETE_REVIEW_REQUIRED' and wr['summary']['decision']=='W0B_INCONCLUSIVE' and wr['summary']['prior_decision']=='FURTHER_WORK_NO_D1B' and wr['manifest_sha256']==RECEIPTS['W0G_MANIFEST.json'],'W0 verdict')
    for x in (ro,man,wr):
        for k in ('strain_access','o4c_access','qualification_authorized'): req(x[k] is False,'W0 access flag')
    for p,h in line['freeze_hashes'].items():
        pinned_git(v,repo,W0_FREEZE,BASE+p,h)
        pinned_git(v,repo,head,BASE+p,h)
    names=[p['event'] for p in man['pairs']]
    req(len(set(names))==len(names)==len(wr['receipts'])==44 and names==[p['event'] for p in ro['rows']]==[p['event'] for p in wr['events']],'W0 order')
    return head,ready,ro,man,wr

def cap(w,sp,initial=RSS_CAP):
    r=w.guard_resources(sp,PAYLOAD)
    r['rss_limit_KiB']=min(RSS_CAP,initial,r['rss_limit_KiB'])
    return r
def grid_for(w,line,c):
    g=line['grid'][c]; sm=float(g['s_min']); grid=np.round(np.arange(-8.,8.+1e-9,.05),6)*sm
    req(len(grid)==N and grid[Z]==0 and sm>0 and w.dig(grid.astype('<f8'))==g['grid_sha256'],'grid hash')
    return grid,sm
def check_pair(w,p,ro,geo):
    ev=ro['event']; req(p['event']==ev and p['cohort']==ro['cohort'] and p['parameter_sha256']==ro['parameter_sha256'],'pair lineage')
    req(ro['context']==w.pinned_context(ro),'pinned generation context')
    for f,model in w.FAMILY.items():
        j=p['jobs'][f]
        req(j['event']==ev and j['family']==f and j['actual_model']==model and j['parameter_sha256']==ro['parameter_sha256'] and j['context_sha256']==w.sb(w.canonical(ro['context'])),'job lineage')
    req(p['available'] is True,'expected all available pairs')
    X,E=(w.checked_array(p['jobs'][f],geo) for f in FAMS)
    req(X is not None and E is not None,'sealed pair missing')
    return X,E
def preflight(repo,w,v,script_hash,expected_head=None):
    req(not OUT.exists(),'preserve prior scientific attempt')
    head,ready,ro,man,wr=freeze(repo,w,v,script_hash,expected_head)
    line=man['lineage']; gen=w.support()
    pilot,gm=w.evidence(repo)
    root,pe=map(Path,line['historical_roots'])
    req(root==Path.home()/'gw' and pe==Path.home()/'gwdata/pe','historical roots')
    gl,recs,_,mods=gen.verify_inputs(repo,root,pe,w.PLAN)
    req({**gl,'freeze_commit':w.GEN_COMMIT}==gm['lineage'],'generation lineage drift')
    req(gl['geometry']==line['historical_geometry'] and gl['historical']==line['historical_source'] and gl['versions']==line['versions'] and gl['patched_source_sha256']==line['patched_source_sha256'],'historical lineage drift')
    sp,retry,cv,rd,q,pm=mods; resources=cap(w,sp)
    for c,n in COUNTS.items():
        grid,sm=grid_for(w,line,c)
        ids=[ev for ev,(co,_) in recs.items() if co==c]
        g=pilot['lineage']['grid'][c]
        sig=np.array([q.verified_metadata(root,recs[ev][1],pm)[1]['sigma_lin'] for ev in ids])
        req(len(ids)==n and ids==line['grid'][c]['events']==g['events'] and np.array_equal(grid,g['grid']) and np.array_equal(sig,g['sigma_lin']) and sig.min()==sm,'historical grid/roster')
    req(list(recs)==[p['event'] for p in man['pairs']],'historical selection order')
    for i,(p,r,e,receipt) in enumerate(zip(man['pairs'],ro['rows'],wr['events'],wr['receipts']),1):
        ev=p['event']; req(e['event']==receipt['event']==ev,'projection identity')
        pp=w.filehash(W0/'projection'/ev/'RESULT.json',receipt['sha256'])
        req(w.read(pp)==e,'W0 projection changed')
        req(all(e['arms'][a]['status']=='UNASSESSABLE' and e['arms'][a]['reason']=='LINEAR_PROJECTION_OUTSIDE_SMALL_PHASE_DOMAIN' for a in ARMS),'W0 guard history')
        X,E=check_pair(w,p,r,line['historical_geometry'][ev]); del X,E
        print(f'[preflight sealed pairs {i}/44] {ev}',file=sys.stderr,flush=True)
    src=sources(v,repo,head); v.source_toys(src); v.decision_toys(); morphology_toys(v)
    req(tg(v,repo,'rev-parse','HEAD')==head and not tg(v,repo,'status','--porcelain'),'repo changed')
    info={'status':'W1N_PREFLIGHT_PASS_NOT_RUN','freeze_commit':head,'readiness_report_sha256':READY_SHA,'runner_sha256':script_hash,'historical_events':44,'sealed_pairs_verified':44,'planned_event_profiles':176,'planned_scan_constructions':88,'grid_points':321,'resources':resources,'scientific_execution_started':False,'qualification_authorized':False,'o4c_access':False}
    return info,ro,man,wr,mods

def components(mask):
    ix=np.flatnonzero(mask); return [x.tolist() for x in np.split(ix,np.flatnonzero(np.diff(ix)>1)+1) if len(x)]
def energy_summary(c,t,e,et,s):
    req(np.isfinite([e,et]).all() and et>=0 and e+et>=0,'energy nonfinite/negative')
    req(s['D_lo']<=e+et,'impossible energy gain')
    remaining=float(e+np.min(c))
    req(remaining+et+float(t[np.argmin(c)])>=0,'negative remaining energy outside screen')
    return {'E0':e,'energy_tau':et,'best_remaining_energy':remaining,'D_over_E0':None if e-et<=0 else s['D']/e,
            'fraction_screen':None if e-et<=0 else [s['D_lo']/(e+et),s['D_hi']/(e-et)],
            'roundoff_excursion':bool(e<0 or remaining<0 or s['D']>e)}
def curvature(c,t,sm):
    z=[]
    for j in (1,2):
        num=float(c[Z+j]+c[Z-j]-2*c[Z])
        err=float(t[Z+j]+t[Z-j]+2*t[Z]+8*EPS*(abs(c[Z+j])+abs(c[Z-j])+2*abs(c[Z])))
        fact=2*(j*.05*sm)**2
        z.append({'spacing_steps':j,'I_curve':num/fact,'I_screen':[(num-err)/fact,(num+err)/fact],'resolved_positive':num>err})
    ratio=z[1]['I_curve']/z[0]['I_curve'] if all(x['resolved_positive'] for x in z) else None
    good=ratio is not None and .8<=ratio<=1.25
    return {'status':'RESOLVED_LOCAL_CURVATURE' if good else 'LOCAL_CURVATURE_SCALE_UNSTABLE' if ratio is not None else 'LOCAL_CURVATURE_UNRESOLVED',
            'h_2h':z,'ratio_2h_over_h':ratio,'sigma_curve_m2':1/math.sqrt(z[0]['I_curve']) if good else None}
def morphology(v,c,t,grid,sm,e,et,sigma_lin=None,sigma_curve=None):
    s=v.screen(c,t); ix=s['candidates']; j=int(np.argmin(c)); q=c-c[j]
    # Adjacent groups use nonempty COMMON interval intersection.
    groups=[]; start=0; lo=c[0]-t[0]; hi=c[0]+t[0]
    for k in range(1,len(c)):
        l=max(lo,c[k]-t[k]); u=min(hi,c[k]+t[k])
        if l<=u: lo,hi=l,u
        else: groups.append((start,k)); start=k; lo=c[k]-t[k]; hi=c[k]+t[k]
    groups.append((start,len(c)))
    basins=[]
    for a,b in groups:
        if a==0 or b==N: continue
        if float(np.max(c[a:b]+t[a:b]))<min(c[a-1]-t[a-1],c[b]-t[b]):
            k=a+int(np.argmin(c[a:b]))
            basins.append({'indices':list(range(a,b)),'canonical_raw_index':k,'Lambda_m2':float(grid[k]),
                'depth_from_zero':float(c[Z]-c[k]),'above_global_minimum':float(q[k]),
                'distance_from_zero_indices':min(abs(x-Z) for x in range(a,b)),'plateau':b-a>1})
    near=[] if not basins else [b for b in basins if b['distance_from_zero_indices']==min(x['distance_from_zero_indices'] for x in basins)]
    ep=[x for x in ix if x in (0,N-1)]; inn=[x for x in ix if 0<x<N-1]
    d={**s,'raw_argmin_index':j,'raw_minimizer_indices':np.flatnonzero(c==c[j]).tolist(),
        'signed_Lambda_m2':float(grid[j]),'Lambda_over_s_min':float(grid[j]/sm),'Lambda_over_half_grid':float(grid[j]/(8*sm)),
        'candidate_Lambda_range_m2':[float(grid[min(ix)]),float(grid[max(ix)])],
        'candidate_over_s_min_range':[float(grid[min(ix)]/sm),float(grid[max(ix)]/sm)],
        'candidate_over_half_grid_range':[float(grid[min(ix)]/(8*sm)),float(grid[max(ix)]/(8*sm))],
        'endpoint_only':bool(ep and not inn),'endpoint_interior_tie':bool(ep and inn),'numerical_tie':len(ix)>1,
        'both_signs':min(ix)<Z<max(ix),'one_sided_endpoint_candidates':[k for k,jj in [(0,1),(N-1,N-2)] if c[k]-t[k]<=c[jj]+t[jj]],
        'c_zero':float(c[Z]),'profile_span':float(np.ptp(c)),'endpoint_q':[float(q[0]),float(q[-1])],
        'endpoint_outward_delta':[float(c[0]-c[1]),float(c[-1]-c[-2])],
        'resolved_interior_local_minima':basins,'nearest_zero_local_minima':near,
        'q_leq_1_fraction':float(np.mean(q<=1)),'q_leq_2_71_fraction':float(np.mean(q<=2.71)),
        'q_leq_1_components':components(q<=1),'q_leq_2_71_components':components(q<=2.71),
        'sigma_lin_m2_unqualified':sigma_lin,'sigma_curve_m2':sigma_curve,**energy_summary(c,t,e,et,s)}
    for nm,sc in [('sigma_lin',sigma_lin),('sigma_curve',sigma_curve)]:
        d['signed_Lambda_over_'+nm]=None if sc is None else float(grid[j]/sc)
        d['candidate_over_'+nm+'_range']=None if sc is None else [float(grid[min(ix)]/sc),float(grid[max(ix)]/sc)]
    return d

def taylor_terms(K,fb,hw,lam):
    weight=np.sum(np.array([np.abs(x)**2 for x in hw.values()]),axis=0)
    phi=K*float(lam)*fb**3; rn=np.expm1(1j*phi)-1j*phi
    return (float(weight.sum()),float(np.sum(weight*phi**2)),float(np.sum(weight*np.abs(rn)**2)),float(np.max(np.abs(phi))))
def taylor_summary(x):
    rho,den,num,peak=map(float,x); req(np.isfinite(x).all() and min(rho,den,num,peak)>=0,'Taylor invalid')
    return {'rho_squared':rho,'weighted_phi_squared_sum':den,'remainder_squared_sum':num,
        'max_abs_phase_rad':peak,'phi_rms_rad':None if rho==0 else math.sqrt(den/rho),'eta_raw':None if den==0 else math.sqrt(num/den)}
def morphology_toys(v):
    grid=np.arange(-160,161,dtype=float)*.05
    t=np.full(N,1e-10); c=np.zeros(N)
    m=morphology(v,c,t,grid,1.,0.,1e-10)
    req(m['zero_consistent'] and not m['resolved_interior_local_minima'] and m['D']==0,'flat morphology')
    c=np.ones(N)*4; c[120]=c[200]=0; c[121:200]=1
    m=morphology(v,c,t,grid,1.,1.,1e-10)
    req(m['both_signs'] and len(m['nearest_zero_local_minima'])==2 and m['D']==1,'symmetric morphology')
    c=np.linspace(0,1,N); m=morphology(v,c,t,grid,1.,1.,1e-10)
    req(m['endpoint_only'] and not m['resolved_interior_local_minima'],'endpoint morphology')
    c=grid**2; cu=curvature(c,t,1.)
    req(cu['status']=='RESOLVED_LOCAL_CURVATURE' and abs(cu['sigma_curve_m2']-1)<1e-12,'curvature toy')
    c=np.ones(N)*3; c[199:202]=0
    m=morphology(v,c,t,grid,1.,3.,1e-10)
    req(m['nearest_zero_local_minima'][0]['indices']==[199,200,201],'plateau toy')
    return True

def worker(repo,w,v,script_hash,head,ev,limit):
    req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<=limit,'worker initial peak RSS')
    auth=w.read(OUT/'START.json')
    req(auth['freeze_commit']==head and auth['runner_sha256']==script_hash and auth['readiness_sha256']==READY_SHA,'worker authorization')
    req(tg(v,repo,'rev-parse','HEAD')==head and sha(Path(__file__).read_bytes())==script_hash,'worker hash/head')
    work=OUT/'events'/ev
    req(w.read(work/'START.json')=={'event':ev,'freeze_commit':head},'event authorization')
    ro,man,wr=[w.read(w.filehash(W0/k,h)) for k,h in RECEIPTS.items()]
    p=next(x for x in man['pairs'] if x['event']==ev); r=next(x for x in ro['rows'] if x['event']==ev)
    old=next(x for x in wr['events'] if x['event']==ev); line=man['lineage']; geo=line['historical_geometry'][ev]; c=p['cohort']
    gen=w.support(); sp,retry,cv,rd,q,pm=gen.support(); root,pe=map(Path,line['historical_roots'])
    pm.source_chain(root); req(v.sha(v.normbytes((root/'module3_run.py').read_bytes()))==v.HASHES['module3_run.py'],'refinement source drift')
    rec=q.get_records(w.read(w.filehash(w.PLAN,w.PLAN_SHA)),pm)[ev][1]
    X,E=check_pair(w,p,r,geo)
    stem,meta=q.verified_metadata(root,rec,pm)
    bp=w.filehash(root/'cache_module1'/f'{stem}.npz',rec['basis_npz_sha256'])
    grid,sm=grid_for(w,line,c); src=sources(v,repo,head)
    defs=v.select(src['module1_event.py'],['Network','Estimator','exact_signal'],{'np':np})
    with np.load(bp,allow_pickle=False) as z:
        fb=z['fb']; K=float(z['K']); ifos=meta['ifos']; df=float(fb[1]-fb[0])
        req(ifos==geo['ifos'] and w.dig(np.asarray(fb,dtype='<f8'))==geo['frequency_sha256'] and K==float(meta['K']) and K!=0 and np.isfinite(K),'geometry/K')
        req(np.allclose(np.diff(fb),df,rtol=1e-8,atol=1e-10) and len(fb)<=round(1/(df*rd.TIME_STEP))<=rd.MAX_FFT,'FFT dimensions')
        href={}; Seff={}
        for i in ifos:
            sw=z[f'sw_{i}'].astype(np.float64)
            with np.errstate(divide='ignore',invalid='ignore'):
                Seff[i]=4*df/sw**2
            href[i]=z[f'href_{i}'].astype(complex)
        net=defs['Network'](fb,np.ones(len(fb),bool),ifos,Seff)
        for i in ifos: req(w.dig(np.asarray(net.sw[i],dtype='<f8'))==r['context']['whitening_sha256'][i],'weight reconstruction drift')
        hw={i:href[i]*net.sw[i] for i in ifos}
        pr=w.parity(X,np.array([hw[i] for i in ifos]))
        coarse=rd.original_refine(root)
        def aligned(x):
            ar={i:x[k].astype(complex) for k,i in enumerate(ifos)}
            rw,d,a=rd.continuous_refine(ar,hw,fb,coarse)
            st=w.stack(np.array([rw[i] for i in ifos]))
            req(np.isfinite(st).all() and np.isfinite([d,a.real,a.imag]).all(),'invalid refinement')
            return st,{'delay_s':float(d),'amplitude':[float(a.real),float(a.imag)],'residual_sha256':w.dig(st),'residual_norm':float(np.linalg.norm(st))}
        try: dx,rx=aligned(X); de,re=aligned(E)
        except (ValueError,RuntimeError) as exc:
            if str(exc) not in ('zero/nonfinite norm','continuous local optimization failed','invalid refinement'): raise
            w.write_new(work/'RESULT.json',{'event':ev,'cohort':c,'status':'UNASSESSABLE','reason':'REFINEMENT_DEGENERACY: '+str(exc),'completed_profiles':0,'peak_RSS_KiB':int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)}); return
        req(rx==old['refinement_XPHM'] and re==old['refinement_EOB'] and w.dig(de-dx)==old['matched_refined_difference_sha256'],'W0 refinement receipt mismatch')
        req(pr==old['reference_relative_L2_error'],'W0 reference parity receipt mismatch')
        del X,E; gc.collect()
        if abs(rx['delay_s'])>=w.TIME_MAX or abs(re['delay_s'])>=w.TIME_MAX:
            w.write_new(work/'RESULT.json',{'event':ev,'cohort':c,'status':'UNASSESSABLE','reason':'TIME_BOUNDARY','completed_profiles':0,'peak_RSS_KiB':int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)}); return
        T=net.stack({i:(1j*K*fb**3*href[i]) for i in ifos})
        J=z['J'].astype(np.float64)
        curves={}; result={}; taylor=np.array([taylor_terms(K,fb,hw,l) for l in grid],dtype=np.float64)
        for arm in ARMS:
            Q=z['Q'+arm].astype(np.float64)
            req(Q.ndim==J.ndim==2 and Q.shape[0]==J.shape[0]==len(dx)==len(de),'nuisance geometry')
            A=defs['Estimator'](Q,J,{3:T}); del Q
            if arm=='A':
                req(abs(A.sigma(3)/float(meta['sigma_lin'])-1)<=w.A_SIGMA_RTOL,'historical A sigma parity')
            cc,tt=v.stream64(A,K,href,net,fb,grid,[dx,de],defs['exact_signal'])
            cu=curvature(cc[0],tt[0],sm)
            aold=old['arms'][arm]; sig=float(aold['sigma_lin_m2'])
            req(np.isfinite(sig) and sig>0,'archived W0 sigma')
            profiles={}
            for f,j in zip(FAMS,range(2)):
                res=(dx,de)[j]; prj=res-A.Q@(A.Q.T@res); ci=A._cinv(prj)
                e,et=v.row64(prj,ci,[np.zeros_like(prj)]); e,et=float(e[0]),float(et[0])
                m=morphology(v,cc[j],tt[j],grid,sm,e,et,sig,cu['sigma_curve_m2'])
                m['curvature_from_X']=cu
                if f=='EOB':
                    m['taylor_at_canonical_minimum']=taylor_summary(taylor[m['raw_argmin_index']])
                    m['taylor_at_W0_raw_Lambda_app']={'status':'OUT_OF_W0_DOMAIN','Lambda_m2':float(aold['Lambda_app_m2']),**taylor_summary(taylor_terms(K,fb,hw,aold['Lambda_app_m2']))}
                profiles[f]=m; curves[f+'_'+arm]=np.stack([cc[j],tt[j]])
            result[arm]=profiles; del A,cc,tt; gc.collect()
            req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<=limit,'worker high-water RSS guard')
    arrays={'grid':grid,'taylor_terms':taylor,**curves}
    ap=work/'PROFILES.npz'
    with ap.open('xb') as f: np.savez(f,**arrays); f.flush(); os.fsync(f.fileno())
    peak=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss); req(peak<=limit,'worker peak RSS')
    w.write_new(work/'RESULT.json',{'event':ev,'cohort':c,'status':'COMPLETE','completed_profiles':4,'reference_relative_L2_error':pr,
        'refinement_XPHM':rx,'refinement_EOB':re,'profiles_sha256':w.sha(ap),'profiles':result,'peak_RSS_KiB':peak,'rss_limit_KiB':limit})

def sum_energy(vals):
    e=0.; t=0.; ab=0.
    for a,b in vals: e+=a; t+=b; ab+=abs(a)
    return e,t+8*len(vals)*EPS*ab
def aggregate(w,v,man,events):
    table=[]; cats={}; all_controls=True; n_profiles=0
    for e in events:
        n_profiles+=e['completed_profiles']
        if e['status']=='COMPLETE':
            all_controls=all_controls and all(e['profiles'][arm]['XPHM']['zero_consistent'] for arm in ARMS)
    for c,n in COUNTS.items():
        es=[x for x in events if x['cohort']==c]; grid,sm=grid_for(w,man['lineage'],c)
        req([x['event'] for x in es]==man['lineage']['grid'][c]['events'],'catalogue event order')
        cat={}; complete=[e for e in es if e['status']=='COMPLETE']; missing=[e['event'] for e in es if e['status']!='COMPLETE']
        if missing:
            for a in ARMS:
                table.append({'cohort':c,'arm':a,'n_planned':n,'n_valid':len(complete),'label':'UNASSESSABLE','missing_events':missing})
            cats[c]={'status':'UNASSESSABLE','missing_events':missing}; continue
        paths=[w.filehash(OUT/'events'/e['event']/'PROFILES.npz',e['profiles_sha256']) for e in es]
        terms=np.zeros((N,4)); keys={f+'_'+a:[] for a in ARMS for f in FAMS}
        for path in paths:
            with np.load(path,allow_pickle=False) as z:
                req(np.array_equal(z['grid'],grid),'stored grid mismatch')
                for k in keys:
                    a=z[k]; req(a.shape==(2,N) and np.isfinite(a).all(),'stored profile geometry')
                    keys[k].append((a[0],a[1]))
                x=z['taylor_terms']; req(x.shape==(N,4) and np.isfinite(x).all(),'Taylor receipt')
                terms[:,:3]+=x[:,:3]; terms[:,3]=np.maximum(terms[:,3],x[:,3])
        storage={'grid':grid,'taylor_terms':terms}
        for arm in ARMS:
            profiles={}; cx,tx=v.total(keys['XPHM_'+arm]); cu=curvature(cx,tx,sm)
            sig=1/math.sqrt(math.fsum(1/e['profiles'][arm]['XPHM']['sigma_lin_m2_unqualified']**2 for e in es))
            for f in FAMS:
                cc,tt=v.total(keys[f+'_'+arm]); storage[f+'_'+arm]=np.stack([cc,tt])
                en,et=sum_energy([(e['profiles'][arm][f]['E0'],e['profiles'][arm][f]['energy_tau']) for e in es])
                m=morphology(v,cc,tt,grid,sm,en,et,sig,cu['sigma_curve_m2']); m['curvature_from_X']=cu
                m['taylor_at_canonical_minimum']=taylor_summary(terms[m['raw_argmin_index']])
                profiles[f]=m
                if f=='XPHM': all_controls=all_controls and m['zero_consistent']
                else: table.append({'cohort':c,'arm':arm,'n_planned':n,'n_valid':n,'s_min_m2':sm,'half_grid_m2':8*sm,
                    **{k:m[k] for k in ('label','D','D_lo','D_hi','signed_Lambda_m2','Lambda_over_s_min','candidate_Lambda_range_m2','endpoint_only','numerical_tie','sigma_lin_m2_unqualified','sigma_curve_m2','signed_Lambda_over_sigma_curve','candidate_over_sigma_curve_range','E0','D_over_E0')}})
            cat[arm]=profiles
        ap=OUT/'catalogues'/f'{c}.npz'; ap.parent.mkdir(exist_ok=True)
        with ap.open('xb') as f: np.savez(f,**storage); f.flush(); os.fsync(f.fileno())
        cats[c]={'status':'COMPLETE','profiles_sha256':w.sha(ap),'arms':cat}
    labs=[x['label'] for x in table]
    decision=v.disposition(labs,control=all_controls)
    both=all(any(x['cohort']==c and x['label']==HI for x in table) for c in COUNTS)
    programme=('NOT_TESTABLE_AT_PRESENT_FIXED_REFERENCE_XE_AGREEMENT_FOR_THIS_METHOD' if decision=='W1N_RELATIVE_EFFECT_PRESENT' and both else 'CLOSE_D_SERIES_'+decision)
    return {'decision':decision,'programme_conclusion':programme,'all_available_X_controls_zero_consistent':all_controls,
            'four_primary_arms':table,'catalogues':cats,'completed_event_profiles':n_profiles,
            'completed_catalogue_profiles':4*sum(x['status']=='COMPLETE' for x in cats.values()),
            'method_qualified':False,'prior_historical_decision':'FURTHER_WORK_NO_D1B','d_series_closed':True,'o4c_access_authorized':False,'D1B_authorized':False}

def launch(repo,w,v,script_hash,head):
    tick=time.monotonic(); info,ro,man,wr,mods=preflight(repo,w,v,script_hash,head)
    req(time.monotonic()-tick<BUDGET,'preflight budget'); sp=mods[0]
    OUT.mkdir(exist_ok=False)
    w.write_new(OUT/'START.json',{'freeze_commit':head,'runner_sha256':script_hash,'readiness_sha256':READY_SHA,'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
       'no_resume':True,'one_scientific_attempt':True,'o4c_access':False,'qualification_authorized':False})
    evs=[]; receipts=[]; active=None; failure=None
    try:
        for i,p in enumerate(man['pairs'],1):
            ev=p['event']; active=ev; work=OUT/'events'/ev; work.mkdir(parents=True,exist_ok=False)
            w.write_new(work/'START.json',{'event':ev,'freeze_commit':head})
            rs=cap(w,sp,info['resources']['rss_limit_KiB']); lim=rs['rss_limit_KiB']; start=time.monotonic()
            peak=w.guarded([sys.executable,str(Path(__file__).resolve()),'--_worker','--repo',str(repo),'--expected-script-sha256',script_hash,
                '--expected-freeze-commit',head,'--event',ev,'--rss-limit',str(lim)],work/'worker.log',min(tick+BUDGET,start+EVENT_BUDGET),sp,lim,PAYLOAD)
            rr=w.read(work/'RESULT.json'); req(rr['event']==ev and rr['cohort']==p['cohort'] and rr['peak_RSS_KiB']<=lim,'worker receipt')
            if rr['status']=='COMPLETE': w.filehash(work/'PROFILES.npz',rr['profiles_sha256'])
            else: req(rr['status']=='UNASSESSABLE' and rr['completed_profiles']==0,'invalid event status')
            evs.append(rr); receipts.append({'event':ev,'sha256':w.sha(work/'RESULT.json'),'sampled_peak_RSS_KiB':peak,'elapsed_seconds':time.monotonic()-start})
            print(json.dumps({'event_complete':ev,'events':i,'profiles':sum(x['completed_profiles'] for x in evs),'peak_RSS_KiB':rr['peak_RSS_KiB'],'status':rr['status']}),flush=True)
        active=None
        summary=aggregate(w,v,man,evs)
        req(time.monotonic()-tick<BUDGET and tg(v,repo,'rev-parse','HEAD')==head and not tg(v,repo,'status','--porcelain'),'budget or repository changed')
        for k,h in RECEIPTS.items(): w.filehash(W0/k,h)
    except BaseException as exc:
        failure=type(exc).__name__+': '+str(exc)
        summary={'decision':'W1N_BLOCKED','programme_conclusion':'CLOSE_D_SERIES_W1N_BLOCKED','method_qualified':False,'prior_historical_decision':'FURTHER_WORK_NO_D1B','d_series_closed':True,'o4c_access_authorized':False,'D1B_authorized':False,'completed_event_profiles':sum(e['completed_profiles'] for e in evs),'completed_catalogue_profiles':0}
    report={'status':'W1N_COMPLETE_REVIEW_REQUIRED' if failure is None else 'W1N_BLOCKED','freeze_commit':head,'runner_sha256':script_hash,'readiness_sha256':READY_SHA,
        'preflight':info,'scientific_attempt_consumed':True,'active_event':active,'completed_events':len(evs),'active_seconds':time.monotonic()-tick,'blockers':[] if failure is None else [failure],
        'events':evs,'receipts':receipts,'summary':summary,'new_waveform_calls':0,'noise_simulations':0,'strain_access':False,'o4c_access':False,'qualification_authorized':False}
    w.write_new(OUT/'W1N_REPORT.json',report)
    printable={k:x for k,x in summary.items() if k!='catalogues'}
    w.emit({'status':report['status'],'completed_events':len(evs),'active_seconds':report['active_seconds'],'blockers':report['blockers'],'summary':printable,
        'report_sha256':w.sha(OUT/'W1N_REPORT.json'),'o4c_access':False})
    return 0 if failure is None else 2

def verify_existing(repo,w,v,h,expected_report):
    req(expected_report is not None,'expected report SHA required')
    rp=w.filehash(OUT/'W1N_REPORT.json',expected_report)
    report=w.read(rp)
    head,_,ro,man,wr=freeze(repo,w,v,h,report['freeze_commit'])
    req(report['runner_sha256']==h and report['readiness_sha256']==READY_SHA and report['scientific_attempt_consumed'] is True,'report lineage')
    req(report['o4c_access'] is False and report['qualification_authorized'] is False and report['strain_access'] is False and report['new_waveform_calls']==0,'scope mismatch')
    start=w.read(OUT/'START.json')
    req(start['freeze_commit']==head and start['runner_sha256']==h and start['one_scientific_attempt'] is True,'attempt marker mismatch')
    es=report['events']; rs=report['receipts']; req(len(es)==len(rs)==report['completed_events'],'event count')
    req([x['event'] for x in es]==[x['event'] for x in man['pairs'][:len(es)]],'event prefix mismatch')
    for e,r in zip(es,rs):
        ev=e['event']; req(r['event']==ev and w.read(w.filehash(OUT/'events'/ev/'RESULT.json',r['sha256']))==e,'event receipt mismatch')
        if e['status']=='COMPLETE':
            p=w.filehash(OUT/'events'/ev/'PROFILES.npz',e['profiles_sha256'])
            with np.load(p,allow_pickle=False) as z:
                grid,sm=grid_for(w,man['lineage'],e['cohort'])
                req(np.array_equal(grid,z['grid']),'event grid mismatch')
                for f in FAMS:
                    for arm in ARMS:
                        c,t=z[f+'_'+arm]; saved=e['profiles'][arm][f]
                        screen=v.screen(c,t)
                        req(all(saved[k]==x for k,x in screen.items()),'event screen mismatch')
    ss=report['summary']
    if report['status']=='W1N_COMPLETE_REVIEW_REQUIRED':
        req(len(es)==44 and len(ss['four_primary_arms'])==4 and not report['blockers'],'complete report mismatch')
        controls=all(e['profiles'][a]['XPHM']['zero_consistent'] for e in es if e['status']=='COMPLETE' for a in ARMS)
        for c in COUNTS:
            cat=ss['catalogues'][c]
            if cat['status']!='COMPLETE': continue
            with np.load(w.filehash(OUT/'catalogues'/f'{c}.npz',cat['profiles_sha256']),allow_pickle=False) as z:
                grid,sm=grid_for(w,man['lineage'],c); req(np.array_equal(z['grid'],grid),'catalogue grid mismatch')
                for f in FAMS:
                    for arm in ARMS:
                        cc,tt=z[f+'_'+arm]; m=cat['arms'][arm][f]; screen=v.screen(cc,tt)
                        req(all(m[k]==x for k,x in screen.items()),'catalogue screen mismatch')
                        if f=='XPHM': controls=controls and screen['zero_consistent']
        req(v.disposition([x['label'] for x in ss['four_primary_arms']],control=controls)==ss['decision'],'final decision mismatch')
    else: req(report['status']=='W1N_BLOCKED' and ss['decision']=='W1N_BLOCKED' and report['blockers'],'blocked report mismatch')
    w.emit({'status':'W1N_REPORT_REVERIFIED','report_sha256':expected_report,'recorded_status':report['status'],'completed_events':len(es),'decision':ss['decision'],
            'programme_conclusion':ss['programme_conclusion'],'new_waveform_calls':0,'new_scans':0,'o4c_access':False})
    return 0

def main():
    p=argparse.ArgumentParser(description=__doc__)
    m=p.add_mutually_exclusive_group(required=True); m.add_argument('--precheck',action='store_true'); m.add_argument('--authorize-post04-only',action='store_true'); m.add_argument('--_worker',action='store_true'); m.add_argument('--self-test',action='store_true'); m.add_argument('--verify-existing',action='store_true')
    p.add_argument('--repo',type=Path); p.add_argument('--expected-script-sha256'); p.add_argument('--expected-freeze-commit'); p.add_argument('--event'); p.add_argument('--rss-limit',type=int); p.add_argument('--readiness-module',type=Path); p.add_argument('--expected-report-sha256')
    a=p.parse_args()
    if a.self_test:
        req(a.readiness_module is not None,'need pinned readiness module')
        v=load_module(a.readiness_module,V2_SHA,'w1n_frozen_float64'); morphology_toys(v); print('W1N MORPHOLOGY/CURVATURE/PLATEAU SELF-TEST PASS'); return 0
    req(a.repo and a.expected_script_sha256,'repo/hash required'); repo=a.repo.resolve()
    w,v=modules(repo); h=a.expected_script_sha256.lower()
    if a._worker:
        req(a.event and a.rss_limit and a.expected_freeze_commit and 0<a.rss_limit<=RSS_CAP,'worker args')
        worker(repo,w,v,h,a.expected_freeze_commit,a.event,a.rss_limit); return 0
    if a.verify_existing: return verify_existing(repo,w,v,h,a.expected_report_sha256)
    if a.precheck:
        info,*_=preflight(repo,w,v,h,a.expected_freeze_commit); w.emit(info); return 0
    req(a.expected_freeze_commit is not None,'exact prechecked freeze commit required')
    return launch(repo,w,v,h,a.expected_freeze_commit)
if __name__=='__main__': sys.exit(main())
