"""One-dimensional Gaussian transport dual for mu |Y|^6, |Y|^8."""
from pathlib import Path
import sys
from fractions import Fraction as F
from math import ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'late_cv'))
from fallback import gaussian
sys.path.insert(0,str(here.parent/'channel'))
import orbit

def grid():
    d=F(1,50)
    tab=[gaussian(i*d,1) for i in range(301)]
    w=[F()]*(len(tab))
    for i,(s,t) in enumerate(zip(tab,tab[1:])):
        hi=s[1]-t[0]
        lo=s[0]-t[1]
        w[i]+=max(0,(i+1)*hi-(s[2]-t[3])/d)
        w[i+1]+=max(0,(s[3]-t[2])/d-i*lo)
    return [F(ceil(u*10**35),10**35) for u in w],tab[-1][-1]


def bound(p,budget,w,tail):
    knots=list(range(0,2000,2))+list(range(2000,18001,10))
    scale=10**30
    # The same affine tangent minorizes the penalty over an entire segment.
    # At an endpoint take the smaller of adjacent tangent values.
    pen={i:sum(t*F(i,1000)**q for q,t in budget.items()) for i in knots}
    for i,j in zip(knots,knots[1:]):
        m=F(i+j,2000)
        for k in (i,j):
            a=sum(t*m**(q-1)*(m+q*(F(k,1000)-m)) for q,t in budget.items())
            pen[k]=min(a,pen[k])
    c=[(i,v*scale//1) for i,v in pen.items()]
    # scale/1000^p is an integer.
    n=scale//1000**p
    assert n*1000**p==scale
    charge=sum(m*max((i+20*k)**p*n-v for i,v in c) for k,m in enumerate(w))/scale
    fee=sum(t*orbit.base[q] for q,t in budget.items())
    # For |Z| <= 6 and s>=18 the highest term alone wins.
    q=max(budget)
    assert p<=q<=14 and budget[q]*18**(q-p)>=F(4,3)**p
    loss=24**p*tail
    return dict(fee=str(fee),body=str(charge),tail=str(loss),upper=str(fee+charge+loss))


def run():
    w,tail=grid()
    return {6:bound(6,{4:239,6:F('21.4')},w,tail),8:bound(8,{4:440,6:1620,10:F('.04')},w,tail)}


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=1))
