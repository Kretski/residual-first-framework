#!/usr/bin/env python3
"""W1-N POST04 v0.3 computational readiness ONLY; no historical scan route.

All stress geometries are fixed here before reading archived scalar norms.
Sparse: u=(1,-1,0,...)/sqrt(2), v=(0,0,1,-1,...)/sqrt(2).
Dense: u alternating signs/4, v alternating signed blocks of 2/4, length 16.
Each stress catalogue uses 321 arithmetic columns, only +2 s_min nonzero.
These are constructed arithmetic fixtures, not physical phase curves.
Per family/cohort: repeat the minimum, lower middle, maximum ideal B norm
pair n times, and use each actual norm once in a fourth aggregate. Also use
all 44 norm pairs once, purely arithmetic (not a physical combined cohort).
Norm-matched: a=b=L*u; L=min(2*rho,R); r=R*(cos*u+sin*v);
distribute D_ref proportional to 2*R*L-L^2. Infeasible targets are labelled.
Independent cancellation: a=b=sqrt(B/2)*u; r=(L/2+d/(2*L))*u+.25*L*v;
d=D_ref/n, B=4*rho*R+4*rho^2. B=0 is an infeasible scale.
Both geometries, both cases, D_ref=.8,1,1.2. No tuning to observed norms.
The synthetic independent case deliberately exercises large cancellation
even if the actual residual norm cannot realize that cancellation.
"""
import argparse, ast, hashlib, json, math, os, subprocess, sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.optimize import minimize_scalar

EPS32=2.0**-23
EPS64=2.0**-52
FLOOR=1e-10
Z=160
N=321
LO='LOW_GAIN_ON_GRID'
HI='APPRECIABLE_ON_GRID'
UN='NUMERICALLY_UNRESOLVED'
BASE='scanner/gw/validation/o4c_d1_engineering/'
W0='audit/W0_POST03_v1/'
HIST='a6486bd4fc2047224cf193773a021ee8cb005ba1'
FREEZE='5563ccf210eafe8c5e480dd3f226dc52092a742d'
PROTOCOL='181b589852d580b54d90e80ae0c0a06d1b953ab539e64c9842eea7eb879dbf37'
HASHES={
 'module1_event.py':'37fafe2dcdebe7581508032d27338376ad8fd8d8f8d9e16f462a1c516cae8177',
 'module3_run.py':'0b125d9eea5271f2731d2dfc40c698c02bb4d356b9d5bfb95914ca9cee003735',
 'd1a_readiness_v1.py':'702ccac4e548019da80cc39a056b48f19a89834edc3bb2c200e01d6066fd36b4'}
ARTIFACTS={
 'W0A_ROSTER.json':'6df8c46aea1133c5ed212fd312eff026d2b30b8dd0df4bdc2dafca6396679893',
 'W0G_MANIFEST.json':'e17d0784fc03ce870a921d5d74608bcfdf7aa216699a03543ffe7dff41917860',
 'W0_REPORT.json':'3fa5d2eaff251a4bfbfff11f9f31ec10a16acfb09006cc44231b236102bb0f8a'}
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def normbytes(b): return b.replace(b'\r\n',b'\n')
def git(repo,*args):
    return subprocess.check_output(['git','-C',str(repo),*args],stderr=subprocess.PIPE,timeout=180)
def textgit(repo,*args): return git(repo,*args).decode().strip()
def pinned(b,h,name):
    require(sha(b)==h,'SHA-256 mismatch: '+name)
    return b
def select(src,names,env,hook=None):
    nodes=[n for n in ast.parse(src.decode()).body if isinstance(n,(ast.ClassDef,ast.FunctionDef)) and n.name in names]
    require({n.name for n in nodes}==set(names),'AST source symbols missing')
    if hook: hook(nodes)
    exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),'<pinned toy AST>','exec'),env)
    return env
def absquad(a,b):
    # The same stored float32 rows, no added full double matrix.
    v=np.zeros(a.shape[0])
    for start in range(0,a.shape[1],1<<16):
        v+=np.sum(np.abs(a[:,start:start+(1<<16)].astype(np.float64)*b[:,start:start+(1<<16)].astype(np.float64)),axis=1)
    return v
def add_before_delete(nodes,cls,var,stmt):
    node=next(n for n in nodes if n.name==cls)
    fn=next(n for n in node.body if isinstance(n,ast.FunctionDef) and n.name=='__init__')
    ix=[i for i,n in enumerate(fn.body) if isinstance(n,ast.Delete) and any(isinstance(t,ast.Name) and t.id==var for t in n.targets)]
    require(len(ix)==1,'historical AST instrumentation anchor changed')
    fn.body[ix[0]:ix[0]]=ast.parse(stmt).body
def tau_for_scan(scan,R):
    r=R-scan.Q@(scan.Q.T@R)
    v=np.zeros(len(scan.g))
    for k in range(0,len(r),scan.CHUNK):
        v+=np.sum(np.abs(scan.B[:,k:k+scan.CHUNK].astype(np.float64)*r[k:k+scan.CHUNK]),axis=1)
    return FLOOR+32*EPS32*(2*v+scan.abs_quad)
def screen(c,t,zero=Z):
    require(c.shape==t.shape and c.ndim==1 and np.isfinite(c).all() and np.isfinite(t).all() and (t>=0).all(),'invalid curve/screen')
    l=float(np.min(c-t)); u=float(np.min(c+t))
    ix=np.flatnonzero(c-t<=u)
    dlo=max(0.,float(c[zero]-t[zero]-u))
    dhi=max(0.,float(c[zero]+t[zero]-l))
    require(dhi>=dlo,'reversed D envelope')
    label=HI if dlo>=1 else LO if dhi<1 else UN
    return dict(D=float(c[zero]-c.min()),D_lo=dlo,D_hi=dhi,width=dhi-dlo,
                label=label,candidates=ix.tolist(),zero_consistent=bool(zero in ix),
                tau_median=float(np.median(t)),tau_max=float(t.max()),
                tau_candidate_min_max=float(t[ix].max()),precision_warning=bool(np.any(t[ix]>=.1)))
def total(rows):
    require(len(rows)>0,'missing catalogue')
    c=np.zeros(N); t=np.zeros(N); ab=np.zeros(N)
    for v,w in rows:
        c+=v; t+=w; ab+=abs(v)
    return c,t+8*len(rows)*EPS64*ab
def disposition(labels,control=True,blocked=False):
    if blocked: return 'W1N_BLOCKED'
    if not control: return 'W1N_CONTROL_BLOCKED'
    require(len(labels)==4,'four arms required')
    if HI in labels: return 'W1N_RELATIVE_EFFECT_PRESENT'
    if all(x==LO for x in labels): return 'W1N_LOW_GAIN_ON_FIXED_GRID'
    return 'W1N_INCONCLUSIVE'
def energy_check(r,ci,s):
    e=float(r@ci); t=FLOOR+32*EPS32*float(np.sum(abs(r*ci)))
    require(e+t>=0,'negative energy')
    require(s['D_lo']<=e+t,'impossible explained energy')
    return None if e-t<=0 else [s['D_lo']/(e+t),s['D_hi']/(e-t)]
def source_toys(src):
    e=select(src['module1_event.py'],['Network','Estimator','exact_signal','ProfileScan'],{'np':np})
    ei=select(src['module1_event.py'],['Network','Estimator','exact_signal','ProfileScan'],{'np':np,'absquad':absquad},
       lambda ns:add_before_delete(ns,'ProfileScan','arows','self.abs_quad=absquad(arows,b)'))
    old=select(src['module3_run.py'],['Scan','fast_refine','stack_w'],{'np':np,'me':SimpleNamespace(**e)})
    new=select(src['module3_run.py'],['Scan'],{'np':np,'me':SimpleNamespace(**ei)},
       lambda ns:add_before_delete(ns,'Scan','sc','self.abs_quad=sc.abs_quad'))
    f=np.arange(20.,36.); ifos=['T1','T2']; band=np.ones(len(f),bool)
    # Unit whitening, positive uniform frequencies, fixed synthetic complex reference.
    net=e['Network'](f,band,ifos,{i:np.full(len(f),4.) for i in ifos})
    href={'T1':80*(1+.2j)*np.exp(.07j*f),'T2':65*(.7-.4j)*np.exp(-.09j*f)}
    n=2*len(f)*len(ifos); k=np.arange(n,dtype=float)
    Q=np.linalg.qr(np.column_stack([np.ones(n),np.sin(.41*k)]))[0]
    J=np.column_stack([.08*np.cos(.23*k),.04*np.sin(.39*k)])
    P=np.eye(n)-Q@Q.T; Jp=P@J; C=np.eye(n)+Jp@Jp.T
    smin=1e-11; grid=np.round(np.arange(-8.,8.+1e-9,.05),6)*smin
    K=.02/(smin*f[-1]**3)
    def independent(lam):
        h=[href[i]*(np.cos(K*lam*f**3)-1+1j*np.sin(K*lam*f**3)) for i in ifos]
        return np.concatenate([v for w in h for v in (w.real,w.imag)])
    require(np.max(abs(e['exact_signal'](grid[200],K,href,net,f)-independent(grid[200])))<1e-11,'phase/stack convention')
    A=e['Estimator'](Q,J,{3:independent(smin)/smin})
    evt={'A':A,'K':K,'href':href,'net':net,'fb':f}
    a=old['Scan'](evt,'A',grid); b=new['Scan'](evt,'A',grid)
    require(a.B.tobytes()==b.B.tobytes() and a.g.tobytes()==b.g.tobytes(),'instrumented row/G parity')
    aa=np.array([P@independent(l) for l in grid]); bb=np.linalg.solve(C,aa.T).T
    out=[]
    for ix in [0,120,160,200,320]:
        R=independent(grid[ix]); r=P@R
        c=a.chi(R); c2=b.chi(R); t=tau_for_scan(b,R)
        ref=-2*(bb@r)+np.sum(aa*bb,axis=1)
        require(c.tobytes()==c2.tobytes(),'instrumented chi parity')
        require(np.all(abs(c-ref)<=t),'direct float64 reference outside screen')
        require(c[Z]==0. and int(np.argmin(c))==ix and np.count_nonzero(c==c.min())==1,'wrong sign/injected grid point')
        s=screen(c,t); require(ix in s['candidates'],'known minimum excluded')
        energy_check(r,np.linalg.solve(C,r),s)
        out.append({'injected_index':ix,'argmin':int(np.argmin(c)),'envelope':s,'max_absolute_reference_error':float(max(abs(c-ref)))})
    renv=select(src['d1a_readiness_v1.py'],['require','normw','continuous_refine'],{'np':np,'minimize_scalar':minimize_scalar,'TIME_MAX':.1,'TIME_STEP':5e-5})
    hw=href; delay=17e-6; amp=.8+.23j
    dw={i:amp*hw[i]*np.exp(-2j*np.pi*f*delay) for i in ifos}
    rw0,d0,_=old['fast_refine'](dw,hw,f)
    rw,d,fit=renv['continuous_refine'](dw,hw,f,old['fast_refine'])
    n0=renv['normw'](rw0); n1=renv['normw'](rw)
    require(n1<=n0 and n1/renv['normw'](dw)<1e-6 and abs(d-delay)<5e-8 and abs(fit-amp)<1e-4,'refinement synthetic parity')
    return {'injections':out,'refinement':{'coarse_delay_s':d0,'refined_delay_s':d,'true_delay_s':delay,'relative_residual':n1/renv['normw'](dw)},'bitwise_original_instrumented':True}
def decision_toys():
    c=np.zeros(N); t=np.full(N,FLOOR); s=screen(c,t)
    require(s['zero_consistent'] and len(s['candidates'])==N and s['label']==LO,'flat X')
    require(energy_check(np.zeros(4),np.zeros(4),s) is None,'energy-zero denominator')
    c[0]=c[-1]=-2; q=screen(c,t)
    require(q['candidates']==[0,320] and q['label']==HI,'boundary tie')
    v,w=total([(c,t)]+[(np.zeros(N),t)]*23)
    require(screen(v,w)['label']==HI,'weak valid catalogue sum')
    c[0]=c[-1]=-1; require(screen(c,t)['label']==UN,'threshold straddle')
    require(disposition([LO]*4)=='W1N_LOW_GAIN_ON_FIXED_GRID','all low')
    require(disposition([HI,LO,UN,None])=='W1N_RELATIVE_EFFECT_PRESENT','mixed effect')
    require(disposition([LO,LO,UN,None])=='W1N_INCONCLUSIVE','unresolved/missing')
    require(disposition([HI]*4,False)=='W1N_CONTROL_BLOCKED','control precedence')
    require(disposition([HI]*4,False,True)=='W1N_BLOCKED','integrity precedence')
    return True
def vectors(kind):
    if kind=='sparse':
        u=np.zeros(16);v=u.copy();u[:2]=[1,-1];v[2:4]=[1,-1]
        return u/np.sqrt(2),v/np.sqrt(2)
    return (-1.)**np.arange(16)/4,(-1.)**(np.arange(16)//2)/4
def ideal(row): 
    rho,R=row
    return 4*rho*R+4*rho*rho
def stress_one(rows,target,kind,mode):
    u,v=vectors(kind); m=len(rows)
    cap=[max(0.,2*R*min(2*rho,R)-min(2*rho,R)**2) for rho,R in rows]
    if mode=='norm_matched' and math.fsum(cap)<target:
        return {'status':'NORM_MATCHED_INFEASIBLE','capacity':math.fsum(cap)}
    curves=[]; refs=[]
    for j,(rho,R) in enumerate(rows):
        if mode=='norm_matched':
            L=min(2*rho,R); d=target*cap[j]/math.fsum(cap)
            if L>0 and R>0:
                x=np.clip((L*L+d)/(2*R*L),-1.,1.)
                r=R*(x*u+np.sqrt(max(0.,1-x*x))*v)
            else: r=R*v
        else:
            L=np.sqrt(ideal((rho,R))/2); d=target/m
            require(L>0,'zero ideal scale')
            r=(L/2+d/(2*L))*u+.25*L*v
        a=np.zeros((N,16)); a[200]=L*u; b=a.copy()
        ref=-2*(b@r)+np.sum(a*b,axis=1)
        af=a.astype(np.float32); bf=b.astype(np.float32)
        af64=af.astype(np.float64); bf64=bf.astype(np.float64)
        c=-2*(bf64@r)+np.sum(af64*bf64,axis=1)
        t=FLOOR+32*EPS32*(2*np.sum(abs(bf64*r),axis=1)+np.sum(abs(af64*bf64),axis=1))
        require(np.all(abs(c-ref)<=t),'event arithmetic envelope')
        curves.append((c,t)); refs.append(ref)
    c,t=total(curves); ref=np.sum(refs,axis=0,dtype=np.float64)
    s=screen(c,t); dr=float(ref[Z]-ref.min())
    require(abs(dr-target)<1e-7*max(1,target),'independent target construction not achieved')
    enclosed=bool(np.all(abs(c-ref)<=t) and s['D_lo']<=target<=s['D_hi'] and s['D_lo']<=dr<=s['D_hi'])
    correct=(s['label']==LO if target==.8 else s['label']==HI if target==1.2 else s['label'] in (HI,UN))
    width_ok=target==1 or s['width']<=.2
    return {'status':'PASS' if enclosed and correct and width_ok else 'FAIL','D_ref':target,
            'D_direct64':dr,'enclosed':enclosed,'correct_label':correct,'width_met':width_ok,**s}
def stress_suite(norms):
    out=[]
    for family in ['XPHM','EOB']:
        allrows=[]
        for cohort in ['search','confirm']:
            rows=norms[cohort][family]; allrows+=rows
            ss=sorted(rows,key=ideal); m=len(ss)
            for name,group in [('small',[ss[0]]*m),('lower_median',[ss[(m-1)//2]]*m),('maximum',[ss[-1]]*m),('aggregate',rows)]:
                for kind in ['sparse','dense']:
                    for target in [.8,1.,1.2]:
                        for mode in ['norm_matched','arithmetic_cancellation']:
                            out.append({'family':family,'cohort':cohort,'scale':name,'geometry':kind,'mode':mode,'n_terms':m,'target':target,'ideal_tau_scale':math.fsum(FLOOR+32*EPS32*ideal(x) for x in group),**stress_one(group,target,kind,mode)})
        for kind in ['sparse','dense']:
            for target in [.8,1.,1.2]:
                for mode in ['norm_matched','arithmetic_cancellation']:
                    out.append({'family':family,'cohort':'all44_arithmetic_only','scale':'aggregate','geometry':kind,'mode':mode,'n_terms':len(allrows),'target':target,'ideal_tau_scale':math.fsum(FLOOR+32*EPS32*ideal(x) for x in allrows),**stress_one(allrows,target,kind,mode)})
    return out
def local_sources(root,refinement):
    return {k:pinned(normbytes((root/k if k!='d1a_readiness_v1.py' else refinement).read_bytes()),h,k) for k,h in HASHES.items()}
def archive(repo):
    head=textgit(repo,'rev-parse','HEAD')
    require(head==textgit(repo,'rev-parse','44ca76e^{commit}'),'HEAD not W0 closure')
    require(textgit(repo,'branch','--show-current')=='o4c-d1-engineering' and not textgit(repo,'status','--porcelain'),'repository not clean/on branch')
    require(textgit(repo,'rev-parse','HEAD^')==FREEZE,'W0 closure parent')
    require(textgit(repo,'rev-parse','v3.0-stopped-0-edge^{commit}')==HIST,'historical tag drift')
    expected={BASE+W0+k for k in [*ARTIFACTS,'SHA256SUMS.txt']}
    require(set(textgit(repo,'diff','--name-only',FREEZE,head).splitlines())==expected,'unexpected W0 closure paths')
    data={k:json.loads(pinned(git(repo,'show',head+':'+BASE+W0+k),h,k)) for k,h in ARTIFACTS.items()}
    roster,man,rep=(data[k] for k in ARTIFACTS)
    require(roster['status']=='W0A_REFERENCE_ROSTER_SEALED_W0G_REQUIRED' and len(roster['rows'])==44 and roster['certified_archived_pairs']==0,'W0A roster')
    require(man['status']=='W0G_PAIRS_SEALED_REVIEW_REQUIRED' and man['logical_jobs']==88 and man['available_pairs']==44 and man['internal_model_calls']==90 and len(man['pairs'])==44 and man['roster_sha256']==ARTIFACTS['W0A_ROSTER.json'],'W0G seal')
    require(rep['status']=='W0B_COMPLETE_REVIEW_REQUIRED' and rep['summary']['decision']=='W0B_INCONCLUSIVE' and rep['summary']['prior_decision']=='FURTHER_WORK_NO_D1B' and rep['manifest_sha256']==ARTIFACTS['W0G_MANIFEST.json'],'W0 report verdict')
    require(rep['lineage']==man['lineage']==roster['lineage'] and rep['lineage']['freeze_commit']==FREEZE,'W0 lineage')
    for o in (man,rep):
        for k in ('strain_access','o4c_access','qualification_authorized'):
            require(o[k] is False,'unexpected W0 authorization '+k)
    es=rep['events']; names=[e['event'] for e in es]
    require(len(names)==len(set(names))==44 and names==[e['event'] for e in roster['rows']]==[e['event'] for e in man['pairs']],'roster identity')
    norms={}; inv=[]
    for cohort,n in [('search',24),('confirm',20)]:
        these=[e for e in es if e['cohort']==cohort]; g=rep['lineage']['grid'][cohort]
        require(len(these)==n and [e['event'] for e in these]==g['events'],'cohort identity')
        sm=float(g['s_min']); require(np.isfinite(sm) and sm>0,'grid scale')
        grid=np.round(np.arange(-8.,8.+1e-9,.05),6)*sm
        require(sha(grid.astype('<f8').tobytes())==g['grid_sha256'],'grid hash')
        norms[cohort]={f:[] for f in ('XPHM','EOB')}
        for e in these:
            r={'event':e['event'],'cohort':cohort,'rho':float(e['historical_reference_network_snr'])}
            for fam in ('XPHM','EOB'):
                R=float(e['refinement_'+fam]['residual_norm'])
                require(np.isfinite([r['rho'],R]).all() and r['rho']>0 and R>=0,'norms invalid')
                norms[cohort][fam].append((r['rho'],R)); r[fam+'_residual_norm']=R
            for arm in 'AB':
                a=e['arms'][arm]; require(a['status']=='UNASSESSABLE' and a['reason']=='LINEAR_PROJECTION_OUTSIDE_SMALL_PHASE_DOMAIN','W0 guard history mismatch')
            inv.append(r)
    src={}
    for k,h in HASHES.items():
        ref=HIST+':scanner/gw/'+k if k!='d1a_readiness_v1.py' else head+':'+BASE+'code/'+k
        src[k]=pinned(normbytes(git(repo,'show',ref)),h,k)
    return head,src,norms,inv

def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True); mode.add_argument('--self-test',action='store_true'); mode.add_argument('--readiness-only',action='store_true')
    p.add_argument('--source-root',type=Path); p.add_argument('--refinement-source',type=Path)
    p.add_argument('--repo',type=Path); p.add_argument('--protocol',type=Path); p.add_argument('--out',type=Path); p.add_argument('--expected-script-sha256')
    a=p.parse_args()
    if a.self_test:
        require(a.source_root and a.refinement_source and not a.repo and not a.out,'self-test source paths only')
        source_toys(local_sources(a.source_root,a.refinement_source)); decision_toys()
        require(stress_one([(1.,1.)]*24,.8,'dense','arithmetic_cancellation')['status']=='PASS','small stress test')
        require(stress_one([(100.,100.)]*24,1.2,'dense','arithmetic_cancellation')['status']=='FAIL','large stress must block')
        require(stress_one([(1.,0.)]*24,.8,'sparse','norm_matched')['status']=='NORM_MATCHED_INFEASIBLE','infeasible norm')
        print('PINNED SOURCE TOY SIGN/STACK/GLS/PARITY/REFINEMENT: PASS')
        print('SYNTHETIC DECISION/ENERGY/WEAK/BOUNDARY/STRESS: PASS')
        return 0
    require(a.repo and a.protocol and a.out and a.expected_script_sha256 and not a.source_root and not a.refinement_source,'explicit readiness paths/hash required')
    require(not a.out.exists(),'preserve prior readiness receipt')
    report={'stage':'W1N_POST04_READINESS_v1','status':'W1N_READINESS_BLOCKED','readiness_only':True,'historical_attempt_consumed':False,
        'historical_profiles_evaluated':0,'physical_waveform_calls':0,'strain_access':False,'o4c_access':False,'qualification_authorized':False,
        'scientific_execution_authorized':False,'script_sha256':sha(Path(__file__).read_bytes()),'protocol_sha256':PROTOCOL,
        'source_normalized_sha256':HASHES,'archived_json_sha256':ARTIFACTS,'numpy':np.__version__,'python':sys.version,'blockers':[]}
    try:
        require(report['script_sha256']==a.expected_script_sha256.lower(),'script hash mismatch')
        pinned(a.protocol.read_bytes(),PROTOCOL,'v0.3 draft')
        head,src,norms,inv=archive(a.repo)
        report.update(closure_commit=head,scalar_inventory=inv,fixture_geometry=__doc__)
        report['source_toy_tests']=source_toys(src); report['decision_toys_pass']=decision_toys()
        report['stress_fixtures']=stress_suite(norms)
        cases=report['stress_fixtures']; failures=[{k:x[k] for k in ('family','cohort','scale','geometry','mode','target','width','label','enclosed','width_met')} for x in cases if x['status']=='FAIL']
        report['stress_summary']={'planned':len(cases),'passed':sum(x['status']=='PASS' for x in cases),
            'norm_matched_infeasible':sum(x['status']=='NORM_MATCHED_INFEASIBLE' for x in cases),'failed':len(failures),
            'precision_warnings':sum(x.get('precision_warning',False) for x in cases),'failed_cases':failures}
        if failures: report['blockers'].append('One or more frozen threshold-neighbouring arithmetic stress fixtures failed v0.3 acceptance.')
        else: report['status']='W1N_READINESS_PASS_REVIEW_REQUIRED'
        require(textgit(a.repo,'rev-parse','HEAD')==head and not textgit(a.repo,'status','--porcelain'),'repository changed during readiness')
    except Exception as exc:
        report['status']='W1N_READINESS_BLOCKED'; report['blockers'].append(type(exc).__name__+': '+str(exc))
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x',encoding='utf-8',newline='\n') as f: json.dump(report,f,indent=2,allow_nan=False); f.write('\n')
    sm=report.get('stress_summary',{})
    print(json.dumps({'status':report['status'],'output':str(a.out),'report_sha256':sha(a.out.read_bytes()),
        'stress_summary':{k:v for k,v in sm.items() if k!='failed_cases'},'first_failed_cases':sm.get('failed_cases',[])[:6],
        'blockers':report['blockers'],'historical_profiles_evaluated':0,'scientific_execution_authorized':False,'o4c_access':False},indent=2))
    return 0 if report['status']=='W1N_READINESS_PASS_REVIEW_REQUIRED' else 2
if __name__=='__main__': sys.exit(main())
