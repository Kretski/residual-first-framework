"""Estimator interface accepts only observation IDs, q, f and SEM."""
import numpy as np
from scipy.stats import norm
T=norm.ppf(.975)

def design(q,sem,order):
    if order not in (3,5) or np.any(q<=0) or np.any(sem<=0):
        raise ValueError("invalid design")
    X=np.column_stack([q,q**3]+([q**5] if order==5 else []))
    W=X/sem[:,None]
    scale=np.linalg.norm(W,axis=0)
    U,R=np.linalg.qr(W/scale,mode='reduced')
    condition=np.linalg.cond(R)
    if not np.isfinite(condition) or condition>1e4 or np.linalg.matrix_rank(R)<R.shape[0]:
        raise ValueError("rank/condition")
    invR=np.linalg.solve(R,np.eye(R.shape[0]))
    G=invR/scale[:,None]
    return G@U.T, G@G.T, condition

def quadratic_set(a,b,c):
    """Solve a*x*x+b*x+c<=0. Return kind and boundaries."""
    # No approximate zero classification: exact computed float zero is the degenerate case.
    if a==0:
        if b==0: return ('all',-np.inf,np.inf) if c<=0 else ('empty',np.nan,np.nan)
        root=-c/b
        return ('left',-np.inf,root) if b>0 else ('right',root,np.inf)
    d=b*b-4*a*c
    if d<0: return ('all',-np.inf,np.inf) if a<0 else ('empty',np.nan,np.nan)
    if d==0 and a<0: return ('all',-np.inf,np.inf)
    root=np.sqrt(d)
    m=-.5*(b+np.copysign(root,b))
    roots=[m/a,c/m] if m!=0 else [-b/(2*a)]*2
    lo,hi=sorted(roots)
    return ('finite',lo,hi) if a>0 else ('disjoint',lo,hi)

def fit(q,sem,f,order):
    P,V,condition=design(q,sem,order)
    co=(f/sem)@P.T
    valid=np.isfinite(co).all(axis=1)&(co[:,0]>0)
    b1,b3=co[:,0],co[:,1]
    lam=np.divide(2*b3,b1,out=np.full(len(f),np.nan),where=valid)
    detect=valid & (np.abs(b3)/np.sqrt(V[1,1])>T)
    sign=np.where(detect,np.sign(b3),0).astype(np.int8)
    a=b1*b1-T*T*V[0,0]
    b=-4*b1*b3+4*T*T*V[0,1]
    c=4*b3*b3-4*T*T*V[1,1]
    kinds=np.full(len(f),'invalid',dtype='U8')
    lo=np.full(len(f),np.nan);hi=lo.copy()
    # Vectorized normal finite case; generic quadratic fallback for other cases.
    disc=b*b-4*a*c
    main=valid&(a>0)&(disc>=0)
    m=-.5*(b[main]+np.copysign(np.sqrt(disc[main]),b[main]))
    first=m/a[main]
    second=np.divide(c[main],m,out=first.copy(),where=m!=0)
    lo[main]=np.minimum(first,second);hi[main]=np.maximum(first,second);kinds[main]='finite'
    for i in np.flatnonzero(valid&~main):
        kinds[i],lo[i],hi[i]=quadratic_set(a[i],b[i],c[i])
    return dict(co=co,V=V,condition=condition,valid=valid,lam=lam,detect=detect,sign=sign,
                kind=kinds,lo=lo,hi=hi)

def analyze(observed,order):
    if set(observed)!= {'id','q','sem','f'}: raise ValueError("unexpected inputs")
    ids=observed['id'];q=observed['q'];sem=observed['sem'];f=observed['f']
    # Group only by supplied design, never by any truth label, retaining opaque ID order.
    _,group=np.unique(np.concatenate([q,sem],axis=1),axis=0,return_inverse=True)
    n=len(ids);dim=(order+1)//2
    out=dict(id=ids.copy(),co=np.full((n,dim),np.nan),V=np.full((n,dim,dim),np.nan),
             condition=np.full(n,np.nan),valid=np.zeros(n,bool),lam=np.full(n,np.nan),
             detect=np.zeros(n,bool),sign=np.zeros(n,np.int8),kind=np.full(n,'invalid',dtype='U8'),
             lo=np.full(n,np.nan),hi=np.full(n,np.nan))
    for k in np.unique(group):
        idx=np.flatnonzero(group==k)
        try:
            a=fit(q[idx[0]],sem[idx[0]],f[idx],order)
        except (ValueError,np.linalg.LinAlgError):
            continue
        for name,value in a.items(): out[name][idx]=value
    return out
