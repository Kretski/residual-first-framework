"""Separate QR oracle; never called by the production estimator."""
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
from generator import cells,settings,means,LAWS,lambda_true
T=norm.ppf(.975)
def power(delta):
    return norm.sf(T-delta)+norm.cdf(-T-delta)
D50=brentq(lambda d:power(d)-.5,0,10)
D80=brentq(lambda d:power(d)-.8,0,10)
def predict(q,r,mean,lam,order):
    H=np.column_stack([np.ones(len(q)),q*q]+([q**4] if order==5 else []))
    u,R=np.linalg.qr(H)
    mu=np.linalg.solve(R,u.T@(mean/q))
    Ri=np.linalg.solve(R,np.eye(len(mu)));V=r*r*(Ri@Ri.T)
    h=np.zeros(len(mu));h[:2]=[-lam,2]
    d=(h@mu)/np.sqrt(h@V@h)
    snr=abs(mu[1])/np.sqrt(V[1,1])
    proj=2*mu[1]/mu[0]
    grad=np.zeros(len(mu));grad[:2]=[-proj/mu[0],2/mu[0]]
    invalid=float(norm.cdf(-mu[0]/np.sqrt(V[0,0])))
    if invalid>1e-12: raise RuntimeError("oracle invalid bound unresolved")
    # Tiny floating projections of algebraically linear laws must not be used as physical r_p.
    base_snr=abs(mu[1])/np.sqrt(V[1,1]/r**2)
    return dict(mu=mu,V=V,projection=float(proj),bias=float(proj/lam-1) if lam else None,
                se=float(np.sqrt(grad@V@grad)),d=float(d),snr=float(snr),
                p_cover=float(norm.cdf(T-d)-norm.cdf(-T-d)),p_detect=float(power(snr)),
                p_joint=float(norm.sf(T-np.sign(lam)*mu[1]/np.sqrt(V[1,1]))) if lam else None,
                r50=float(base_snr/D50) if lam else None,r80=float(base_snr/D80) if lam else None,
                p_invalid=invalid)
def all_predictions():
    result={}
    for key in cells():
        g,q,r=settings(key)
        for li,law in enumerate(LAWS):
            lam=0 if law=='L' else lambda_true(g)
            for order in (3,5):
                result[(*key,li,order)]=predict(q,r,means(q,g,law),lam,order)
    return result
def oracle_checks(o):
    expected=[
      (0,3,.02255790,.01150356,1.961024,.4995328235,89.045214,.004543464,.003178391),
      (0,5,.00030118,.04388103,.006864,.9499946037,22.810900,.001163909,.000814215),
      (2,3,-.06405744,.01192363,5.372637,.0003216453,78.425388,.004001596,.002799325),
      (2,5,-.00083455,.04555543,.018319,.9499615559,21.924876,.001118700,.000782589)]
    for gi,order,b,se,d,c,snr,r50,r80 in expected:
        p=o[gi,1,0,3,order];lam=lambda_true((2,4,6)[gi])
        assert max(abs(p['bias']-b),abs(p['se']/abs(lam)-se),abs(p['p_cover']-c))<=2e-6
        assert max(abs(p['d']-d),abs(p['snr']-snr))<=2e-5
        assert max(abs(p['r50']-r50),abs(p['r80']-r80))<=2e-9
    for gi,order,ri,p,c in [(0,3,3,1,.943089),(0,3,4,.843324,.949510),
       (0,5,3,.813643,.95),(0,5,4,.118408,.95),
       (2,3,3,1,.896944),(2,3,4,.743516,.946318),
       (2,5,3,.782496,.949999),(2,5,4,.113075,.95)]:
        o1=o[gi,1,ri,3,order]
        assert max(abs(o1['p_detect']-p),abs(o1['p_cover']-c))<=2e-6
    # Verify additional quoted Q and D projection checks.
    for gi,order,b,c in [(0,3,-.00200280,.946520),(0,5,-.00000505,.95),
                          (2,3,.00111811,.948992),(2,5,-.00000158,.95)]:
        p=o[gi,1,0,2,order]; assert max(abs(p['bias']-b),abs(p['p_cover']-c))<=2e-6
    assert abs(o[2,2,0,3,3]['bias']-(-.16635271))<=2e-6
    assert abs(o[2,2,0,3,5]['bias']-(-.00567470))<=2e-6
    return "ORACLE CHECKS PASS"
