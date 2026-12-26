"""BDG-R v0.4 truth generator. Call only from the authorized runner."""
import numpy as np
from itertools import product

GAMMAS=(2,4,6)
WINDOWS=(.2,.3,.5)
NOISE=(.0001,.0005,.001,.0008,.003)
LAWS=('L','P','Q','D')
ENTROPY=2026122601

def cells():
    for gi,wi,ri in product(range(3),range(3),range(5)):
        if ri>=3 and wi!=1: continue
        yield gi,wi,ri

def settings(key):
    gi,wi,ri=key
    return GAMMAS[gi], np.linspace(.05,WINDOWS[wi],24), NOISE[ri]

def count(key,law):
    gi,wi,ri=key
    return 5000 if (wi,ri)==(1,0) and (law=='L' or (gi==1 and law in ('P','Q'))) else 2000

def lambda_true(g,x=2):
    return (x-1)/(2*x*g)+1/(4*x*x*(x-1))-(g+2*x)/(8*x**3)

def exact_bdg(q,g,x=2):
    s=q*q
    A=16*x*x+(2*g+8*x+8)*s+2*s*s
    B=s*(s+4*x-4)*(s*s+(4*x+2*g-4)*s+8*g*x)
    return np.sqrt(2*B/(A+np.sqrt(A*A-4*B)))

def means(q,g,law):
    a=2*g*.5
    lam=lambda_true(g) if law!='L' else 0.
    if law=='L' or (g==4 and law in ('P','Q')):
        return np.sqrt(a)*q
    if law=='P': return np.sqrt(a)*q*(1+lam*q*q/2)
    if law=='Q': return np.sqrt(a)*q*np.sqrt(1+lam*q*q)
    if law=='D': return exact_bdg(q,g)
    raise ValueError(law)

def generate():
    data=[]; keys=[]; reps=[]; truths=[]; designs=[]
    for key in cells():
        g,q,r=settings(key)
        rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence(ENTROPY,spawn_key=key)))
        noise=rng.standard_normal((max(count(key,l) for l in LAWS),24))
        for law in LAWS:
            n=count(key,law)
            data.append(means(q,g,law)[None,:]+noise[:n]*(r*q)[None,:])
            keys.extend([(*key,LAWS.index(law))]*n)
            reps.extend(range(n))
            truths.extend([0. if law=='L' else lambda_true(g)]*n)
            designs.extend([(key[1],key[2])]*n)
    f=np.concatenate(data)
    if len(f)!=279000: raise RuntimeError("dataset count")
    # Independent stream for IDs/order; opaque IDs have no cell information.
    perm=np.random.Generator(np.random.PCG64(np.random.SeedSequence(ENTROPY,spawn_key=(99,)))).permutation(len(f))
    ids=np.arange(len(f),dtype=np.int64)
    designs=np.asarray(designs,dtype=np.int8)[perm]
    q=np.stack([np.linspace(.05,WINDOWS[w],24) for w in range(3)])[designs[:,0]]
    r=np.asarray(NOISE)[designs[:,1]]
    observed=dict(id=ids,q=q,sem=r[:,None]*q,f=f[perm])
    truth=dict(id=ids,key=np.asarray(keys,dtype=np.int8)[perm],rep=np.asarray(reps,dtype=np.int32)[perm],
               lam=np.asarray(truths)[perm])
    return observed,truth

def generator_checks():
    import sympy as sp
    p,x,g,z=sp.symbols('p x g z',positive=True)
    s=p*p
    # Lower/upper spin basis, dimensionless h_0(p)-E_-(0); A includes condensate density projector.
    A=sp.Matrix([[s+g,-2*p],[-2*p,s+4*x]])
    Am=A.subs(p,-p)
    B=sp.diag(g,0)
    L=A.row_join(B).col_join((-B).row_join(-Am))
    E=sp.symbols('E')
    expected=E**4-(16*x*x+(2*g+8*x+8)*s+2*s*s)*E**2+s*(s+4*x-4)*(s*s+(4*x+2*g-4)*s+8*g*x)
    assert sp.expand(L.charpoly(E).as_expr()-expected)==0
    a1=2*g*(x-1)/x
    lam=(x-1)/(2*x*g)+1/(4*x*x*(x-1))-(g+2*x)/(8*x**3)
    a2=a1*lam
    a3=sp.symbols('a3')
    expr=sp.expand(expected.subs(E**2,a1*p*p+a2*p**4+a3*p**6))
    assert sp.cancel(expr.coeff(p,2))==0 and sp.cancel(expr.coeff(p,4))==0
    third=sp.solve(expr.coeff(p,6),a3)[0]
    assert sp.cancel(third.subs({x:2,g:6})-sp.Rational(31,128))==0
    fn=sp.lambdify((p,x,g),L,'numpy')
    for gamma in GAMMAS:
        e=np.linalg.eigvals(fn(0.,2.,gamma))
        assert np.max(np.abs(np.sort(e.real)-np.array([-8.,0.,0.,8.])))<=1e-7
        assert np.max(np.abs(e.imag))<=1e-7
        for w in WINDOWS:
            q=np.linspace(.05,w,24)
            for qi,ref in zip(q,exact_bdg(q,gamma)):
                e=np.linalg.eigvals(fn(qi,2.,gamma))
                assert np.max(np.abs(e.imag))<=1e-10
                assert abs(np.sort(e.real)[2]/ref-1)<=1e-10
    assert sum(max(count(k,l) for l in LAWS) for k in cells())==75000
    assert sum(count(k,l) for k in cells() for l in LAWS)==279000
    return "GENERATOR CHECKS PASS"
