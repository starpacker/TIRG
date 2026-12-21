"""A weighted contraction near unit rate for the original 3D active stochastic flow."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import cache
from math import ceil,isqrt
import json
assert __debug__
def orbit(i):return tuple(sorted(map(abs,i)))
S={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if 0<sum(x*x for x in i)<=9}
add=lambda i,j:tuple(x+y for x,y in zip(i,j))
reps=sorted(set(map(orbit,S)))
assert len(S)==122 and len(reps)==9 and sum(S.values())==6372

def sqrt(q):
    return F(isqrt(ceil(q*10**40)-1)+1,10**20) if q else F()

def lattice():
    def c(i,j):
        if i not in S:return F()
        return sqrt(F(81*sum(a*b for a,b in zip(i,j))**2,S[i]*S[j]))
    rows={k:Counter() for k in reps}
    for i in reps:
        for j in S:
            k=add(i,j)
            if k not in S:continue
            r=add(k,j)
            v=c(i,j)
            rows[i][i]+=v*v/2
            if r in S:rows[i][orbit(r)]+=v*c(r,j)/2
    v={i:1 for i in reps}
    def step(x):return {i:sum(a*x[j] for j,a in row.items()) for i,row in rows.items()}
    for _ in range(120):
        y=step(v)
        v={i:ceil(a*10**16/max(y.values())) for i,a in y.items()}
    y=step(v)
    cap=max(y[i]/v[i] for i in reps)
    assert min(v.values())>0 and cap<=F('3.82')**2
    # Recheck the old convolution bounds on the nonzero projection.
    p=q=F()
    for k in reps:
        a=b=F()
        for i in [*S,(0,0,0)]:
            j=tuple(t-u for t,u in zip(k,i))
            if j not in S and j!=(0,0,0):continue
            a+=F(2*S[k],S.get(i,0)+S.get(j,0))
            if i in S and j in S:
                other=tuple(t-u for t,u in zip(i,j))
                b+=F(S[k],S[i]*S[j]*(1+(other not in S)))
        p=max(a,p)
        q=max(b,q)
    assert p<=80 and q<F('1.529')**2
    # T <= 4.5 or T >= 4.5.
    tiny=F('.0008')*12**2+F('.04')*(F('3.82')+1)*sqrt(F(21))
    large=F('.02')*(F('1.529')+2*sqrt(F(2,9)))*sqrt(F(408))
    assert max(tiny,large)<1
    return dict(gradient_variance=str(cap),orbits=reps,vector=list(v.values()),convolution=[str(p),str(q)],
                low=str(tiny),high=str(large))

@cache
def exp(z,upper):
    # For either sign, (1+z/n)^n <= exp(z) <= (1-z/n)^(-n).
    n=2**24
    unit=10**36
    assert abs(z)<n
    x=ceil(unit/(1-z/n)) if upper else (unit*(1+z/n))//1
    for _ in range(24):x=(x*x+(unit-1 if upper else 0))//unit
    return F(x,unit)

@cache
def phi(a):
    den=1-F('.03058')*sqrt(a)
    full=F('.008')*a
    return min(full,F('.0004')*a/den) if den>0 else full

def verify():
    # W = 1 + sum exp((a N+b A)/2-k). Positivity costs upper exponent, negativity lower.
    specs=[(F('1.8'),F(),F(23)),(F('.55'),F('.13'),F(35))]
    rows=[]
    for a,b,k in specs:
        C=122*a+6372*b
        L=a-a*a
        D=b+F('.9514')*a-2*a*b
        E=F('.9676')*b-b*b
        assert D>0 and E>=0
        assert D+9*E+min(0,L)/9-C/1500>=F('.5')
        rows.append((a,b,k,C,L,D,E))
    assert specs[1][1]*1500/2>=specs[1][2] and 4*F('.008')<F('.25')
    depth=0
    leaves=0
    limit=F('.001')
    def visit(l,u,s,t,j):
        nonlocal depth,leaves
        # l..u for N, s..t for A.
        l=max(l,s/81)
        u=min(u,t/9)
        s=max(s,9*l)
        t=min(t,81*u)
        if u<l or t<s:return
        r=4*((F() if u<=21 and t<=408 else phi(t))-limit)
        value=r
        for a,b,k,C,L,D,E in rows:
            drift=C-L*(l if L>=0 else u)-D*s-E*max(9*s,s*s/u if u else 0)
            upper=r+drift>0
            z=(a*u+b*t)/2-k if upper else (a*l+b*s)/2-k
            value+=(r+drift)*exp(z,upper)
        if value<=0:
            depth=max(depth,j)
            leaves+=1
            return
        assert j<52,(j,float(l),float(u),float(s),float(t),float(value))
        if 10*(u-l)>t-s:
            m=F(21) if l<21<u else (l+u)/2
            visit(l,m,s,t,j+1)
            visit(m,u,s,t,j+1)
        else:
            m=F(408) if s<408<t else (s+t)/2
            visit(l,u,s,m,j+1)
            visit(l,u,m,t,j+1)
    visit(F(),F(170),F(),F(1500),0)
    return dict(rate='1.998',leaves=leaves,depth=depth,specs=[list(map(str,s)) for s in specs])
def run():return dict(lattice=lattice(),drift=verify())
if __name__=='__main__':print(json.dumps(run(),indent=1))
