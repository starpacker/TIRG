"""Single-time U^j times a power of an observed mode or an oriented triple."""
from pathlib import Path
from math import factorial,comb,ceil,prod
from fractions import Fraction as F
import sys,json
from functools import cache
here=Path(__file__).resolve().parent
for f in ['six_j','six_defect','orbit_new']:sys.path.insert(0,str(here.parent/f))
from reread import merged
from apply import out,load,sm,h
from static_mom import mass,up,delta
import cubic_cost as c
K=(9,18,45)
norms=merged()[0]
dt=load('stein_leg/checked')
extra=load('stein_perp/weighted')
g0=load('stein_diss/block')
raw=load('stein/transfer')
P={r:[min(F(q[str(r)]['0']['upper']) for q in (g0,raw))]+
     [F(extra[str(r)][str(j)]['bound']) for j in range(1,r//2)] for r in norms}
for r in P:
    if r>2:P[r][1]=min(P[r][1],F(dt['TV2'][str(r)]))
@cache
def angle(a,b,u,r):
    m=sum(u)
    n=m+a+b
    if not n:return F(1)
    x=F(n,r)
    H=min(F(b+m),2*x)
    e=min(H,m)
    v=up(F(1,9),(H-e)/2)
    if m:
        v*=prod(up(F(j,m),F(j,2))*up(F(1,k),F(j,2*m)*e) for k,j in zip(K,u))
    opts=[]
    for i,y in enumerate(P[r]):
        z=F(m+b)-H*(1+i)
        if z<0:continue
        q=up(y,H/2)*up(norms[r],x-H/2)
        if z+a:
            q*=up(F(a,z+a),F(a,2))*up(z/(z+a),z/2)
        opts.append(q)
    return v*min(opts)
@cache
def even(k,a,b):
    # E(V^(2a) |G_i|^(2b)) by the b-size-biased exponential.
    q=mass+k
    return F(factorial(b))/q**b*sum(comb(a,j)*sm.gauss(1,a-j)*(2/q)**j*
          (prod(range(b,b+j)) if j else 1) for j in range(a+1))
@cache
def mode(k,a,b,inv):
    if a+b==0:return F(1)
    assert inv>0
    l=F(a,2)/inv
    m=F(b,2)/inv
    i,j=int(l),int(m)
    x,y=l-i,m-j
    return prod(up(even(k,i+w,j+z),inv*r*s)
          for w,r in enumerate((1-x,x)) for z,s in enumerate((1-y,y)) if r*s)
@cache
def triple(i,j,g,inv):
    if not g:return c.cross(i,j,inv)
    opts=[]
    for t in ([F(1)] if i==j=='121' else [F(1,5),F(1,3),F(1,2)]):
        u=sm.norm(1,g,t*inv)
        if u is None or ((1-t)*inv<F(1,12) and i+j!='121121'):continue
        opts.append(u*c.cross(i,j,(1-t)*inv))
    return min(opts,default=None)

@cache
def item(slot,d,a,b,g,v,tag):
    # d=0 for J^2, otherwise a single leg of power d
    k=K[slot]
    m=sum(tag)
    n=a+b+m
    opts=[]
    for r in range(2,15,2):
        if r<n or (n==r and g+v+(d or 6)-m):continue
        inv=1-F(n,r)
        cost=angle(a,b,tag,r)
        if d and m:
            cost*=up(F(1,2),F(m,2))*up(F(2,h.sized[k]),min(1-inv,F(m,2)))
            if r>=4 and n==m:
                cost=min(cost,F(dt['leg'][str(k)][str(r)]['upper'])**m)
        if d:
            t=mode(k,v,d-m,inv)*comb(d,m)
        else:
            t=F()
            for i,j,w in tables[slot][(0,)+tag]:
                e=triple(i,j,v,inv)
                if e is None:break
                t+=w*e
            else:
                opts.append(cost*t*c.zero(g,inv))
            continue
        opts.append(cost*t*c.zero(g,inv))
    assert opts,(slot,d,a,b,g,v,tag)
    return min(opts)

tables=[c.tables(j,0) for j in range(3)]
def weighted(slot,d,j,onlyY=False):
    groups=[tuple(l*(i==slot) for i in range(3)) for l in range(d+1)] if d else [x[1:] for x in tables[slot]]
    ans=F()
    for l in ([j] if onlyY else range(j+1)):
        v=2*(j-l)
        for a in range(2*l+1):
            for b in range(v+1):
                ans+=comb(j,l)*delta**(j-l)*comb(2*l,a)*comb(v,b)*sum(item(slot,d,a,b,2*l-a,v-b,u) for u in groups)
    return out(ans)
def run():
    return {k:{str(d):[weighted(i,d,j) for j in range(1+(14-(d or 6))//2)] for d in [0,6,8,10,12,14]}
            for i,k in enumerate(K)}
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
