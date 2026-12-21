"""Static bounds for rows of the forward defect and fourth field powers."""
from pathlib import Path
from runpy import run_path
from math import comb
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
ctx=run_path(str(here.parent/'jac_cost/check.py'))
K,N,pairs,add,q,z,h,delta,field,square,projected,pure,rt,out=(
    ctx[k] for k in ('K','N','pairs','add','q','z','h','delta','field','square','projected','pure','rt','out'))
assert __debug__
def row(k):
    I=[i for i in N if K(i)==k]
    ps={}
    for r in pairs:
        # Row i, input i-r. Average over all signed output directions i.
        val=[z+F('.36')*sum((x-y)*y for x,y in zip(i,r))
             for i in I if K(tuple(x-y for x,y in zip(i,r)))<=81]
        if val:ps[r]=(F(len(val),len(I)),sum(val)/len(I),sum(t*t for t in val)/len(I))
    assert set(N)<=set(ps)
    A,B,C=([ps[i][r] for i in N] for r in range(3))
    sub=projected({r:v[0] for r,v in ps.items() if r in q})
    allrows=projected({r:v[0] for r,v in ps.items()})
    def price(p,l):
        d=F() if l else F(3,2)
        S0=h*h+(p+1)*d
        S1=-2*h*z-d*(z+z**3/6)
        S2=z*z-h-d*(1+z*z/2)
        assert S2<0
        diag=(S0-S1*S1/(4*S2))*pure(p,l)+abs(z*(1-d/2))*pure(p+3,l)+(F(1,4)-d/6)*pure(p+4,l)+pure(p,l+2)/4
        m=[abs(2*t+z+d*(K(i)/F(50)-z/2)) for t,i in zip(B,N)]
        mode=field(p,l,[c-h for c in C])+field(p+1,l,m)+field(p+2,l,[a+(1-d)/2 for a in A])
        E=[a-d/6 for a in A]
        cross=(field(p,l,[b*b/a for a,b in zip(A,B)])+
               field(p+1,l,[2*abs(b*e)/a for a,b,e in zip(A,B,E)])+
               field(p+2,l,[e*e/a for a,e in zip(A,E)]))
        return diag+mode+rt(cross*square(p,l,sub))+square(p,l,allrows)/4
    return [out(sum(comb(j,l)*delta**l*price(2*(j-l),l) for l in range(j+1))) for j in range(5)]
def offdiag(i,j):
    u,v=[dict(a=(1,0,0),d=(-1,-1,0),c=(1,2,0))[b] for b in (i,j)]
    r=add(u,v)
    orbit=[t for t in N if K(t)==K(r)]
    assert len(orbit) in (6,12) and K(r) in (9,72)
    w=abs(z-F('.36')*sum(x*y for x,y in zip(u,r)))
    sub=projected({t:F(1,len(orbit)) for t in orbit})
    W=[F(int(t in orbit),len(orbit)) for t in N]
    def estimate(p,l):
        f=field(p+2,l,W)+2*w*field(p+1,l,W)+w*w*field(p,l,W)
        return (rt(f)+rt(square(p,l,sub))/2)**2
    return [out(sum(comb(t,l)*delta**l*estimate(2*(t-l),l) for l in range(t+1))) for t in range(5)]
def run():
    rows={k:row(k) for k in (9,18,45)}
    c=run_path(str(here.parent/'late_fields/check.py'))
    mm=c['mm']
    fourth={k:[mm.weighted(i,4,j) for j in range(5)] for i,k in enumerate(mm.K)}
    off={i+j:offdiag(i,j) for i in 'acd' for j in 'acd' if i!=j or i=='d'}
    return dict(rows=rows,fourth=fourth,off=off)
if __name__=='__main__': print(json.dumps(run(),indent=2))
