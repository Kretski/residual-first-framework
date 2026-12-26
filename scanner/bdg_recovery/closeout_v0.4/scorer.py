"""Truth join, science gates and separate implementation diagnostics."""
import numpy as np
from scipy.stats import beta,chi2,binom,norm
from generator import cells,LAWS,count
from analyzer import T

def cp(k,n):
    if n==0: return [None,None]
    return [float(beta.ppf(.025,k,n-k+1)) if k else 0.,
            float(beta.ppf(.975,k+1,n-k)) if k<n else 1.]

def summarize(a,idx,lam,expected):
    n=len(idx);V=a['V'][idx[0]];co=a['co'][idx];good=a['valid'][idx]
    finite=good&(a['kind'][idx]=='finite')
    det=a['detect'][idx]&good
    corrected=det&(a['sign'][idx]==np.sign(lam)) if lam else np.zeros(n,bool)
    h=np.zeros(co.shape[1]);h[:2]=[-lam,2]
    cov=good&((co@h)**2<=T*T*(h@V@h))
    values=a['lam'][idx][good]
    width=(a['hi'][idx]-a['lo'][idx])[finite]
    kdet=int(det.sum());kc=int(cov.sum());ks=int(corrected.sum());kinvalid=int((~good).sum())
    med=float(np.median(values)) if len(values) else None
    wp=np.percentile(width,[10,50,90]).tolist() if len(width) else [None]*3
    return dict(N=n,invalid=kinvalid,det=kdet,det_ci=cp(kdet,n),coverage=kc,coverage_ci=cp(kc,n),
      correct_joint=ks if lam else None,sign_ci=cp(ks,kdet) if lam else [None,None],
      relative_bias=med/lam-1 if med is not None and lam else None,absolute_bias=med if not lam else None,
      finite=int(finite.sum()),width_p10_50_90=wp,width_relative=[w/abs(lam) for w in wp] if lam and len(width) else None,
      speed_bias=float(np.median(co[good,0])/expected-1) if good.any() else None,
      mean_co=co.mean(axis=0).tolist(),var_co=co.var(axis=0,ddof=1).tolist(),
      cond=float(a['condition'][idx[0]]))

def gates(m,zero):
    cov=m['coverage_ci'];det=m['det_ci'];sign=m['sign_ci']
    valid=m['invalid']==0
    quant=valid and m['finite']/m['N']>=.99 and cov[0]>=.90 and cov[1]<=.99
    if zero: return {'control':quant and det[1]<=.07}
    direction=valid and det[0]>=.90 and sign[0] is not None and sign[0]>=.98
    return {'sign':direction,'quant':quant and m['relative_bias'] is not None and abs(m['relative_bias'])<=.10}

def verdict(control,sign,quant):
    if not control:return 'CONTROL FAILURE'
    if sign and quant:return 'QUANTITATIVE RECOVERY ON DESIGN'
    if sign:return 'SIGN ONLY ON DESIGN'
    return 'NOT QUALIFIED'

def diagnostics(m,o):
    n=m['N'];err=[]
    for j,(mean,var) in enumerate(zip(m['mean_co'],m['var_co'])):
        v=o['V'][j,j]
        if not abs(mean-o['mu'][j])<=6*np.sqrt(v/n):err.append(f'mean_{j}')
        lo,hi=chi2.ppf([5e-7,1-5e-7],n-1)
        if not lo<=(n-1)*var/v<=hi:err.append(f'variance_{j}')
    for name,p in [('det',o['p_detect']),('coverage',o['p_cover']),('correct_joint',o['p_joint'])]:
        if p is None:continue
        lo=binom.ppf(5e-7,n,max(0.,p-o['p_invalid']))
        hi=binom.ppf(1-5e-7,n,min(1.,p+o['p_invalid']))
        if not lo<=m[name]<=hi:err.append(name)
    return err

def score(truth,answers,oracle):
    for a in answers.values():
        if not np.array_equal(a['id'],truth['id']):raise ValueError("ID mismatch")
    rows=[];fails=[];decisions={}
    for order,a in answers.items():
        control=[];signs=[];quants=[]
        for key in cells():
            for li,law in enumerate(LAWS):
                idx=np.flatnonzero(np.all(truth['key']==(*key,li),axis=1))
                if len(idx)!=count(key,law):raise RuntimeError("count mismatch")
                lam=float(truth['lam'][idx[0]]);p=oracle[(*key,li,order)]
                m=summarize(a,idx,lam,np.sqrt((2,4,6)[key[0]]))
                m.update(key=list(key),law=law,order=order,lambda_truth=lam)
                diag=diagnostics(m,p)
                # Retain exact diagnostic outputs for every cell.
                if diag:fails.append([list(key),law,order,diag])
                if key[1:]==(1,0):
                    if law=='L' or (key[0]==1 and law in ('P','Q')):
                        control.append(gates(m,True)['control'])
                    elif key[0]!=1:
                        gate=gates(m,False)
                        if law=='P':control.append(gate['sign'] and gate['quant'])
                        else:signs.append(gate['sign']);quants.append(gate['quant'])
                other=answers[5 if order==3 else 3]
                w=a['hi'][idx]-a['lo'][idx];w2=other['hi'][idx]-other['lo'][idx]
                pair=(a['kind'][idx]=='finite')&(other['kind'][idx]=='finite')&(w>0)&(w2>0)
                m['paired_width_count']=int(pair.sum())
                m['R5_over_R3_width_median']=float(np.median((w2[pair]/w[pair]) if order==3 else (w[pair]/w2[pair]))) if pair.any() else None
                p3=oracle[(*key,li,3)];p5=oracle[(*key,li,5)]
                m.update(delta_se_ratio_R5_R3=p5['se']/p3['se'],r50=p['r50'],r80=p['r80'],oracle_detection=p['p_detect'],oracle_coverage=p['p_cover'])
                rows.append(m)
        decisions[str(order)]=verdict(all(control),all(signs),all(quants))
    return dict(rows=rows,diagnostic_failures=fails,science_verdicts=decisions if not fails else {str(o):'WITHHELD' for o in answers},
      provisional_ladder=decisions,
      qualification='IMPLEMENTATION CHECK FAILED' if fails else 'IMPLEMENTATION CHECK PASS',
      primary_design='q=0.05..0.3, 24 points, r=0.0001, gamma=2 and 6; null controls N=5000')
