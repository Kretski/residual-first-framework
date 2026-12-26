"""Deterministic tests only. No random numbers."""
import numpy as np
from analyzer import fit,quadratic_set,design
from generator import generator_checks
from oracle import all_predictions,oracle_checks
from scorer import cp,verdict,gates,summarize

def run_tests():
    print(generator_checks())
    q=np.linspace(.05,.3,24);sem=.0001*q
    for order in (3,5):
        _,V,_=design(q,sem,order)
        H=np.column_stack([np.ones(24),q*q]+([q**4] if order==5 else []))
        np.testing.assert_allclose(V,.0001**2*np.linalg.inv(H.T@H),rtol=1e-10,atol=1e-10)
        for b3 in (0.,.2,-.2):
            for b5 in ((0.,.3) if order==5 else (0.,)):
                b=np.array([1.5,b3]+([b5] if order==5 else []))
                A=fit(q,sem,(q*(H@b))[None,:],order)
                np.testing.assert_allclose(A['co'][0],b,rtol=1e-10,atol=1e-10)
        assert not fit(q,sem,-q[None,:],order)['valid'][0]
    assert quadratic_set(1,0,-1)==('finite',-1.,1.)
    assert quadratic_set(-1,0,1)==('disjoint',-1.,1.)
    assert quadratic_set(0,1,-1)==('left',-np.inf,1.)
    assert quadratic_set(0,-1,-1)==('right',-1.,np.inf)
    assert quadratic_set(-1,0,-1)==('all',-np.inf,np.inf)
    assert quadratic_set(1,0,1)[0]=='empty'
    assert cp(0,0)==[None,None]
    assert cp(314,5000)[1]<=.07<cp(315,5000)[1]
    for args,expected in [((False,True,True),'CONTROL FAILURE'),((True,True,True),'QUANTITATIVE RECOVERY ON DESIGN'),
      ((True,True,False),'SIGN ONLY ON DESIGN'),((True,False,True),'NOT QUALIFIED')]:
        assert verdict(*args)==expected
    m=dict(invalid=1,finite=2000,N=2000,coverage_ci=[.94,.96],det_ci=[.95,.99],sign_ci=[None,None],relative_bias=0)
    assert not gates(m,False)['sign'] and not gates(m,False)['quant']
    m.update(invalid=0)
    assert not gates(m,False)['sign']
    A=fit(q,sem,np.vstack([q,-q]),3)
    A['V']=np.broadcast_to(A['V'],(2,2,2))
    A['condition']=np.repeat(A['condition'],2)
    result=summarize(A,np.arange(2),.1,1.)
    assert result['N']==2 and result['invalid']==1 and result['det']==0
    assert result['sign_ci']==[None,None] and not gates(result,False)['sign']
    o=all_predictions();print(oracle_checks(o))
    print("DETERMINISTIC SELFTESTS PASS")
    return o
