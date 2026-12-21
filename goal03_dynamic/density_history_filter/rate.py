"""Upper price of history given the current visible state. Exact envelopes."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,sys
base=Path(__file__).resolve().parent
def load(p):return json.loads((base/p).read_bytes())
def ur(x):
    B=10**24
    r=isqrt(int(x*B**2))
    return F(r+(r*r<x*B**2),B)
def out(x):
    s=10**18
    k=-((-x.numerator*s)//x.denominator)
    return '%d.%018d'%(k//s,k%s)
tail=load('../density_prefix/tail.json')
T=F(tail['T'])
sigmaT2=F(tail['tau2'])/3
C42=ur(1/(2*F('1.732050807568877293')-3))
assert F('1.732050807568877293')**2<=3
def powers():
    vals=load('moments.json')
    return tuple(2*sum(F(x['norm4_squared']) for x in vals[s].values())for s in ('1','-1'))
def history(p2,n2,res2,t=T,x=F(11,16),N=32):
    # p2 and n2 bound the squared L4 norms. res2 bounds the squared
    # visible remainder after projection off current observations.
    u=1/(x**3*(2-x));v=2/((2-x)*(1-x))
    e2=4*res2
    b2=C42*t*p2*n2/2
    hi=u*b2*b2
    lo=F(9,2)*v*t*e2*p2*p2/2
    pos=sum(ur((hi*z+lo)*z) for z in (F(2*j+1,2*N)for j in range(N)))/N
    neg=b2/2+F(4,3)*ur(b2*e2)+e2
    return pos,neg,(pos+neg)/2
def combined(p2,n2,S2,R2=sigmaT2,N=128):
    tab=[]
    for j in range(N):
        z2=F(j,N)*R2
        K=F(j+1,N)*R2
        h=history(p2,n2,R2-z2)[2]
        tab.append((ur(S2)+ur(K))**2+h)
    return max(tab),tab.index(max(tab))
def run(p2,n2,vis=None):
    p,n,h=history(p2,n2,sigmaT2)
    ans=dict(positive=out(p),negative=out(n),history=out(h),norm4sq=[out(p2),out(n2)])
    if vis is not None:
        rate,j=combined(p2,n2,F(vis['projected_U']))
        ans.update(JS_times_four_rate=out(rate),cell=j,KL=out(T*rate+F(tail['tail'])))
    return ans
if __name__=='__main__':
    data=run(*powers())
    print(json.dumps(data,indent=1))
    dest=base/'checked.json'
    if '--store' in sys.argv:
        with dest.open('x') as g:json.dump(data,g,indent=1);g.write('\n')
    else:assert load(dest)==data
