"""TV on the real accepted/rejected kernel against the same H(.9)."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import sys
root=Path(__file__).resolve().parents[3]
sys.path[:0]=[str(root),str(root/'goal03r18')]
import clock as c
from goal03r4_next.a_lower.cone import force
from mpmath import iv
R=iv.mpf
iv.dps=46
sqrt=iv.sqrt
D=F('.9')
m=R(6)
s=R('.100748')
@lru_cache(None)
def z(k):
    p=force.probability(F(k,100))
    q=c.quantile(p/2).a
    assert c.mills(q,15)>=c.rr(p/2)
    return q
def tv(K=90,step=4):
    assert 16%step==0
    def w(k):return (sqrt(R(k+1))-sqrt(R(k)))/(80*sqrt(iv.pi)) if k<300 else R(1)
    weights=[(z(k),w(k)) for k in range(K,301)]
    def upper(i):
        b=sqrt(R(K)*i/3200)
        assert weights[0][0]>b
        return sum((c.mills(q-b,8)+c.mills(q+b,8))*u for q,u in weights)
    values=[upper(i) for i in range(step-1,64,step)]
    return (sum(values[:48//step])*step).b,(sum(values)*step).b
def price(verbose=False):
    d48,d64=tv()
    # Sum both univariate excesses; taking a maximum would also be possible.
    clip=sqrt(2)*s*iv.exp(-m/(2*s))*(iv.exp(R('.9'))+iv.exp(R('.675')))
    loss=m*(d48+d64)+clip
    M=m*m*d64
    if verbose:
        print('TV 48,64',d48,d64)
        print('clip excess bound',clip.b)
        print('mean transfer micro',(loss*10**6).b)
        print('second transfer',M.b)
    return loss.b,M.b
if __name__=='__main__':
    assert __debug__
    price(True)
