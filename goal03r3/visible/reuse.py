"""Existing orbit event, with projected information and optional short-clock prices."""
from pathlib import Path
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base.parents[0]))
sys.path.insert(0,str(base/'clock'))
sys.path.insert(0,str(base/'orbit'))
from goal03r3.vector import even
import calendar_bound as cal
import certify as old
from fractions import Fraction as F
from mpmath import iv
from functools import lru_cache
import csv
iv.dps=50
R=iv.mpf
def rr(q):return R(q.numerator)/q.denominator
def pay(t,K=18):
    u=iv.sqrt(2*t)
    a=K*iv.exp(t)
    x=iv.log(a+iv.sqrt(a*a-1))/u
    return old.mills(x-u,24)+old.mills(x+u,24)-2*K*old.mills(x,23)
def excess(K=18):
    A=R('1.9')
    p=1/(A*(1-iv.exp(-1/A)))
    total=R(0)
    for j in range(49,65):
        c=R(j)/64
        ix=(590 if K==18 else 572)-4*(j-49)
        a,S=min(((x,s) for x,y,s,r,z in cal.grid),key=lambda t:abs(t[0]-F(ix*64,100000)))
        t=c*rr(a)
        q=K*A*c*rr(S)
        # Integrate piecewise chords of the call in its strike with exact weights.
        m=24
        for l in range(m):
            d=p-R(l)/(m*A)
            u=K/d
            v=K/(d-1/(m*A))
            mean=m*A*K*iv.log(v/u)
            assert u<mean and mean<v
            left=pay(t,u) if l==0 else right
            right=pay(t,v)
            q+=((v-mean)*left+(mean-u)*right)/(m*(v-u))
        total+=q
    return total
def stats():
    moment=even.price(even.data(False),even.ratios(False),False)
    inv=even.inverse(even.ratios(False))
    D,r,v,E,u=even.joint(moment,inv,True,False)
    raw=even.inputs(True)[0]
    # True joint warmup KL and the tilt normalization credit.
    rows=list(csv.reader(open(base/'vector/even_sharp.csv')))[1:]
    assert int(rows[48][0])==48
    heat=R(rows[48][9])
    assert heat<R('.028123549')
    return heat,E,u,r,raw
def combine(heat,E,u,r,raw,static,first=1,Ce=130,Co=460,Cd=190,K=18,dmax=R('8.12'),error=R('.000008'),verbose=True):
    b0=u[48]**2/(4*first)
    drift=sum(u[i]**2/(4*Ce)+r[i]**2/(4*Co) for i in range(48,64))
    gate=sum((raw[i+1]**2-E[i])/(4*Cd) for i in range(48,64))
    # Each gate is priced with the conditional density at (X_i,Y_{i+1}).
    call=dmax*excess(K)
    extra=17*(2*iv.exp(-15)+50*R('2.638e-9'))+error
    B=heat+b0+drift+gate+call+extra+static
    if verbose:
        print('warmup, static, first, drift, gate, call, premiums',*[float(x.b) for x in (heat,static,b0,drift,gate,call,extra)])
        print('all labels, kappa',B.b,(B/12).b)
    return B/12
def direction(kappa):
    import json
    lines=json.loads((base/'label/report.json').read_text())['js_lines']
    k=R('.00185556')*R('.988')+kappa
    # Stored values were upper-rounded via pay.up, intervals select safely.
    def value(c,b):
        return R(c)/R('.99996')*k+R(b)
    # Check threshold eligibility with the formula, never via a rounded upper.
    ans=R(1)
    for i,(c,b) in lines.items():
        s=R(int(i))/100
        q=iv.exp(-s)
        C=s*(1-q)/((1+q)*iv.log(2/(1+q))-s*q)
        if C>R('5.49') and C<R(c):ans=min(ans,value(c,b))
    print('direction B',ans.b)
    return ans
if __name__=='__main__':
    direction(combine(*stats(),old.summary()))
