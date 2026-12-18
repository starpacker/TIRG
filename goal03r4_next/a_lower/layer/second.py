"""Updated power window using fresh angular stop loss, T4 transfer and H(.9) layers."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
from mpmath.libmp import to_rational
from functools import lru_cache
import sys,json
here=Path(__file__).resolve().parent
root=here.parents[2]
r3=root/'goal03r3'
sys.path[:0]=[str(root),str(r3/'orthogonal/powerloss')]
from goal03r4_next.a_lower.cone import force
import price_a as A,radii,power_window as PW
import thermal as th
from mpmath import iv
from normal import seed
assert Path(th.__file__).resolve()==r3/'weakdual/spectrum/thermal.py'
assert PW.prices==radii.prices
R=iv.mpf
rr=PW.rr
iv.dps=45
def end(x):return F(*to_rational(x._mpi_[1]))
def replace():
    grid=PW.grid
    levels={x:y for x,u,y,v,i in grid}
    levels[grid[-1][1]]=grid[-1][3]
    for k,(p,v) in force.read().items():
        x=F(k,100)
        levels[x]=min(levels.get(x,1),v)
    hull=[]
    for x,y in sorted(levels.items()):
        if x>1:break
        while len(hull)>1:
            (u,q),(v,r)=hull[-2:]
            if (r-q)*(x-v)<(y-r)*(v-u):break
            hull.pop()
        hull.append((x,y))
    out=[]
    for (x,y),(u,v) in zip(hull,hull[1:]):
        assert 0<(y-v)/(u-x)<1,(x,y,u,v)
        points=[x]+[w for w in map(F,('.170','.172','.176','.180','.184','.188','.192','.196','.200','.204','.208','.212','.216')) if x<w<u]+[u]
        for a,b in zip(points,points[1:]):
            out.append((a,b,y+(v-y)*(a-x)/(u-x),y+(v-y)*(b-x)/(u-x),seed((y-v)/(u-x))))
    print('old grid and merged grid segments',len(grid),len(out))
    PW.grid=out
    PW.prices.cache_clear()
    radii.occupation.cache_clear()
def early(even,odd):
    v=(8*rr(even)+iv.sqrt(R(48))*R('497e-9'))**2+(8*rr(odd)+iv.sqrt(R(48))*R('958e-9'))**2
    th.clock.probability=force.probability
    best=(R(1),)
    for a in range(38,56,2):
        for b in range(48,72,2):
            d=R(1);price=v
            for i in range(1,48):
                k=(a*(48-i)+b*i)//48
                assert 35<=k<90
                m=th.cap(k)
                price+=th.layer(i,k)/(d*m)
                d=1+m*d
            best=min(best,((price*d).b,a,b))
    print('early slopes',best[1:],'N',iv.sqrt(best[0]).b)
    return iv.sqrt(best[0]).b
def price():
    d=json.loads((r3/'thermal.txt').read_text(encoding='utf-8').splitlines()[-1])
    e,o=[F(d['prep'][k]) for k in ('even','odd')]
    replace()
    n=early(e,o)
    val=A.rates(n,True)
    # Replace the exact same additive .00000018164... allowance in every candidate.
    old=F('2.36')**2*F('3.26155e-8')
    fresh=F(6)**2*F('4.72e-12')
    assert fresh<old
    x=end(val)-old+fresh
    assert x<F(d['power']['second'])
    A.W.M.rebase.guard()
    print('M',float(x))
    print('receipt',str(x))
if __name__=='__main__':
    assert __debug__
    price()
