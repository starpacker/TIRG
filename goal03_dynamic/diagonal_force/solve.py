"""Same displacement energies for every cross in a marked forward-force square."""
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/k) for k in ('tilted','joint_forces')]
import install
import force_propose as y
import force_modes as z
import cross_new as x
install.angular_module(z.D)
assert __debug__
@cache
def choices(k,f,h,g,l,i,v):
    A=f[0]+h[0]+i
    B=f[1]+h[1]+v
    result=[]
    n=bool(f[1])+bool(h[1])
    for r in z.ranks:
        if r<A+B:continue
        q=F(A+B,r)
        for t in ([min(F(1),2*q/n),F()] if n and q else [F()]):
            u=x.intensity(k,'D',f,t if f[1] else F(),g,l,1-q)
            if u is None:continue
            w=x.intensity(k,'D',h,t if h[1] else F(),g,l,1-q)
            if w is None:continue
            const,b=z.moment(A,B,r,(0,0,0),t*n/(2*q) if q else F())
            result.append((z.ru(const*x.rt(u*w)),b))
        if not A+B:break
    return result
@cache
def problem(key,idx=None):
    name=key[0]
    k=z.m.K[name]
    f=z.m.keys(name)
    terms=[]
    for g,l,i,v,a in z.m.Uterms(int(key[1])):
        for j,u in enumerate(f):
            for w in f[:j+1]:
                prices=choices(k,u,w,g,l,i,v)
                if not prices:
                    # Symmetric product Cauchy with two separately admissible costs.
                    left=choices(k,u,u,g,l,i,v)
                    right=choices(k,w,w,g,l,i,v)
                    assert left and right
                    prices=[]
                    for b,d in left:
                        for c,e in right:
                            r={key:(d.get(key,F())+e.get(key,F()))/2 for key in set(d)|set(e)}
                            prices.append((x.rt(b*c),r))
                terms.append((a*(1 if u==w else 2),[prices]))
    return 1,terms
z.problem=y.problem=problem
def run():
    if '--propose' in sys.argv:
        return {k:y.solve(k,steps=15) for k in sys.argv[2:]}
    return {k:z.check(k,row) for k,row in install.load('diagonal_force/params').items()}
if __name__=='__main__':print(json.dumps(run(),indent=1))
