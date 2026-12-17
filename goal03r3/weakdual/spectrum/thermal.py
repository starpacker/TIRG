"""Certified propagated RMS for H(.9) at step 48, before the radial correction.
Inputs: exact T4 upper-RMS numbers, either Fractions or decimal strings,
even then odd, in absolute units. Return: mpmath.iv upper endpoint.
"""
from pathlib import Path
from functools import lru_cache
import sys
from mpmath import iv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from local_fit import F,clock,fit
R=iv.mpf
sq=iv.sqrt
rr=clock.rr

def qtail(x):
    assert x>0
    return clock.mills(x,8)

@lru_cache(None)
def shell(k):
    p=clock.probability(F(k,100))
    assert p<F('.01')
    u=rr(p)
    return (clock.quantile(p/2).a,min((R('2.106')*u**(R(3)/8)).b,
             (R('2.559')*u**(R(2)/5)).b),R('.015')*u**(R(2)/5))

@lru_cache(None)
def price(i,k):
    q,w,d=shell(int(k))
    v=R(9)*i/320
    b=2*sq(v)
    hit=iv.exp(v)*(qtail(q-b)+qtail(q+b))
    return (hit+w**2+2*sq(hit)*d).b

@lru_cache(None)
def cap(k):
    return iv.exp(R(int(k))/3200)

@lru_cache(None)
def layer(i,k):
    assert R(28)**R('.1')*9*R('.00115')<R('.015')
    return sum((cap(j+1)-cap(j))*price(i,j) for j in range(k,90))

def energy(even,odd):
    re=8*rr(F(even))+sq(R(48))*R('.000005126')
    ro=8*rr(F(odd))+sq(R(48))*R('.000006847')
    assert min(re,ro)>0
    return re**2+ro**2

def n48(even,odd,verbose=True):
    old=iv.dps
    iv.dps=45
    try:
        e=energy(even,odd)
        candidates,_=fit('.9',48,float(e.b))
        assert len(candidates)==47
        base=sq(e*sum(cap(90)**i for i in range(48)))
        d=R(1);new=e
        for i,k in enumerate(candidates,1):
            k=int(k)
            assert 40<=k<=90
            c=cap(k)
            new+=layer(i,k)/(d*c)
            d=1+d*c
        out=min(sq(new*d).b,base.b)
        if verbose:
            print('48 step H(.9) residual energy, common cap N, layer N',e.b,base.b,out)
            print('chosen thresholds (1e-2)',*[int(x) for x in candidates])
        return out
    finally:iv.dps=old

if __name__=='__main__':
    if len(sys.argv)==3:
        print('sensitivity only, even then odd, absolute T4 RMS',*sys.argv[1:])
        n48(*sys.argv[1:])
    else:
        assert len(sys.argv)==1
        sys.path.insert(0,str(here.parent))
        import certificate
        o,e=certificate.joint()
        n48(e,o)
