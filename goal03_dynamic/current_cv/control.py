"""Quadratic generator control variate for full and camera-weighted current."""
from pathlib import Path
import sys,json
from itertools import combinations_with_replacement
from math import ceil,factorial,prod
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge_flow'))
from bound import h,I,beta,group,K,q,sums,DEN,fmt,rep,idof,ball,price
e0,e1=h.adj.e0,h.adj.e1
zero=61
assert __debug__ and K[zero]==0
rep1=[rep((i,))[0] for i in I]
orbits=sorted(set(rep1),key=lambda i:K[i])
assert len(orbits)==11-1

def F0(i):
    return F(K[i],50)-beta/2
def solve(weight,scale):
    # Coefficients per ordered tuple in the Wick expansion.
    c=[4*sum(weight[o]*h.u(i,j)**2/q[j] for j in I if (o:=sums[i][j]) is not None) for i in I]
    r=[1/(2*(v-e1)) for v in q]
    def eq(b,S):
        a=[r[i]*(c[i]+b*F0(i)-S) for i in I]
        return a,b*(e1-q[zero])+2*e0*a[zero]-2*beta*S,sum(a[i]/q[i] for i in I)-S
    _,u,v=eq(0,0)
    _,A,B=eq(1,0)
    _,C,D=eq(0,1)
    A-=u;B-=v;C-=u;D-=v
    b=(C*v-D*u)/(A*D-B*C)
    S=(B*u-A*v)/(A*D-B*C)
    a,x,y=eq(b,S)
    assert x==y==0
    # Round only the proposed control. Rebuild every residual exactly.
    def fix(x):return F(round(10**14*scale*x),10**14)
    a=list(map(fix,a));b=fix(b)
    assert all(a[rep1[i]]==a[i] for i in I)
    return c,b,a

@lru_cache(None)
def terms():
    out=[]
    for n in (1,2,3,4):
        for t in combinations_with_replacement(I,n-1):
            l=idof.get(tuple(-sum(ball[i][j] for i in t) for j in range(3)))
            if l is None or (t and l<t[-1]):continue
            M=t+(l,)
            if M!=rep(M):continue
            o=len({tuple(sorted(A[i] for i in M)) for A in group})
            out.append((M,o,F(DEN*o*factorial(n),10**6*prod(factorial(v) for v in Counter(M).values()))))
    return out

def build(weight,scale=F(1)):
    c,b,a=solve(weight,scale)
    S=sum(a[i]/q[i] for i in I)
    gamma=sum(c[i]/q[i] for i in I)/2
    const=gamma+b*e0+2*e1*S
    def pair(i,j,k,l):
        m=sums[i][j]
        return F() if m is None else weight[m]*h.u(i,j)*h.u(k,l)
    def coeff(M):
        n=len(M)
        if n==1:return b*(e1-q[zero])+2*e0*a[zero]-2*beta*S
        if n==2:
            i=M[0]
            return c[i]+b*F0(i)+2*a[i]*(e1-q[i])-S
        if n==3:
            t=sum(K[i] for i in M)
            return -b/6+F(2,3)*sum(a[i]*(F(t-2*K[i],100)-beta/2) for i in M)
        i,j,k,l=M
        return (pair(i,j,k,l)+pair(i,k,j,l)+pair(i,l,j,k))/3-sum(a[y] for y in M)/12
    rows=[]
    for word,o,m in terms():
        v=coeff(word)*m
        rows.append([list(word),o,v//1,ceil(v)])
    return rows,const,dict(gamma_U2=fmt(gamma,-1),gamma_corrected=fmt(const,-1),scale=str(scale),
       b=str(b),a=[dict(mode=list(ball[i]),value=str(a[i])) for i in orbits],
       residual12=max(fmt(abs(coeff(M)),-1) for M,o,m in terms() if len(M)<=2))

def run(weight,scale=F(1)):
    rows,const,out=build(weight,scale)
    out.update(price(rows,const))
    return out

if __name__=='__main__':
    print(json.dumps(run([F(1)]*123),indent=2))
