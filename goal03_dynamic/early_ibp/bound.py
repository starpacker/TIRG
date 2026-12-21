"""Early marked expectation, excluding the common signed product term."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
from functools import cache
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'force_review'))
import cross_new as dr
sys.path.insert(0,str(here.parent/'score_apply'))
import static as sc
from static import load,out,Q,mm,rt,up
assert __debug__ and not dr.base_cost.cache_info().currsize
for r in dr.ranks:
    dr.pure[r][0]=min(dr.pure[r][0],mm.norms[r])
assert dr.delta==F('.115') and sc.h.A==F('30.41') and mm.K==(9,18,45)

@cache
def labels(K):
    b,d=dr.upstream.bins(K,'D')
    return sorted({(a,b,int(h>0)) for a,b,c,h in [*b,*d]})

@cache
def second(K,g,l,i,t):
    def pair(f,h):
        return dr.product_price(K,'D',f,h,g,l,i,t)
    v=labels(K)
    base={f:pair(f,f) for f in v}
    assert all(x is not None for x in base.values())
    b=sum(base.values())
    for j,f in enumerate(v):
        for h in v[:j]:
            c=pair(f,h)
            d=rt(base[f]*base[h])
            b+=2*min(c,d) if c is not None else 2*d
    return b

@cache
def triple(slot,g,l,i,t):
    return sum(mm.item(slot,0,i,t,g,l,key[1:]) for key in mm.tables[slot])

def drift(slot,j):
    k=mm.K[slot]
    ans=[F()]*(j+1)
    for g,l,i,t,w in dr.Uterms(j):
        if j==3 and l+t==0:continue
        ans[(g+i)//2]+=w*rt(second(k,g,l,i,t)*triple(slot,g,l,i,t))
    if j==3:
        direct=load('mark_drift/forward')[str(k)]
        pure=dr.graph.gmoment(k,'D',(0,0,1),F(),1,6,0)
        a,d,c=(F('2.974')+x for x in mm.K)
        JJ=F(15)/F('2.974')**3*[1/(2*d*d*c),1/(2*a*d*c),2/(a*d*d)][slot]
        ans[3]=F(direct['radius'])+rt(pure*JJ)
    return ans

def calc(slot):
    k=mm.K[slot]
    coeff=[drift(slot,j) for j in range(4)]
    A=list(map(sum,coeff))
    M=list(map(F,load('score_apply/static')['moments'][str(k)]['0']))
    y6=up(F(15)/F('2.974')**3,F(1,6))+F(load('u_project/checked')['order']['6']['W0_root'])
    R=[]
    for l in range(1,5):
        H=F(l,250)
        z=next(a for a in load('grad_y_ext/slopes') if F(a['max_lag'])==H)
        p=F(z['J_slope'][str(k)]['slope'])
        g=12*H*p*y6**2*rt(Q(3,M,l))
        b=Q(3,A,l)
        R.append(dict(lag=str(H),force=out(b),gradient_twice=out(g),total=out(b+g)))
    return dict(coefficients=[[out(x) for x in row] for row in coeff],U_powers=list(map(out,A)),rows=R)

def run():
    return {a:calc(j) for j,a in enumerate('adc')}

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
