"""Stronger real-ball transport, reusing only the existing frozen rank events."""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from math import ceil
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here))
import tailprice as L
import retest,tube,recheck
def speed(bound):
    return 1+F(3,4)/(38+F(11,5)*bound**2)
def faster(p,t,a,extra):
    # Candidate magnitude from a floating pilot. Verify that the *final* CDF
    # starts in [-M,0] and that the proposed line stays inside [-M,M].
    guess=recheck.guess(p,1.02*t,a,64,16) if extra else tube.guess(p,1.02*t,a,0,0,False)
    limits=np.empty(guess.shape,dtype=int)
    times=np.empty(guess.shape,dtype=object)
    for i in np.ndindex(guess.shape):
        b=max(ceil(10*abs(float(guess[i])))+1,ceil(10.2*float(t[i[1]])))
        assert b<=180
        limits[i]=b
        times[i]=F(float(t[i[1]]))*speed(F(b,10))
        assert times[i]<=F(b,10)
    ans=(recheck.grid if extra else tube.grid)(p,times,a)
    low=999.
    for i in np.ndindex(guess.shape):
        v=F(float(ans[i]))
        assert 0<v<=F(1,2)
        bottom=tube.norm.cdf(int(limits[i])*(tube.norm.step//10)).b
        assert tube.rr(v)>=bottom
        low=min(low,float(ans[i])/float(bottom))
    print('M bounds and smallest probability check ratio',extra,limits.min()/10,limits.max()/10,low,flush=True)
    return ans
def probs(last,t,s,extra=False):
    assert last in (256,512) and len(t)==len(s)==272 and t[0]==s[0]==0
    p=np.array([L.order(last*16384,r) for r in L.ranks],dtype=object)
    a=np.array([F(float(x))/F(float(y)) for x,y in zip(t[1:],s[1:])],dtype=object)
    assert min(a)>0
    return np.column_stack((np.nextafter(p.astype(float),np.inf),faster(p[:,None],t[1:],a,extra)))
def back(levels=(256,),extras=(256,),verbose=True):
    import tiles
    rows=[]
    for n in levels:
        top,idx,t,s=L.checked(n)
        assert np.array_equal(t,tiles.t) and np.array_equal(s,tiles.scale)
        rows.append((str(n),top,probs(n,t,s)))
        if n in extras:
            data=retest.table(n)
            assert data
            rows.append((str(n)+'x64',retest.ceiling(n,top,idx,data),probs(n,t,s,True)))
    result=L.calculate(rows,verbose)
    assert result[0]>0 and result[1]>0 and result[2]<0
    return result
if __name__=='__main__':
    from heat_profile import certify
    import endpoint
    certify()
    endpoint.frozen()
    e,o,u=back()
    a=(u+F('.106401'))**2/(64*(319000*e+709000*o))
    print('positive weighted forward crossing',float(a),float(a)**.5)
