"""Algebra only. No physical integration, Monte Carlo or locked samples."""
from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

# OU time convolution, area through lines, and rational coefficients.
time=2*(Q(1,4)-Q(1,2)+Q(1,3))
assert time==Q(1,6)
a2=3*Q(18,100)**2
assert 4*time*a2/81==Q(8,10000)
print("OU factor",time," 4*a^2*time/81",4*time*a2/81)
for R in [3,7,17,31,63,127,255]:
    count=weighted=0
    for y in range(-R,R+1):
        m=isqrt(R*R-y*y)
        for z in range(-m,m+1):
            x=isqrt(R*R-y*y-z*z)
            h=x*x+y*y+z*z
            assert (R-1)**2<h<=R*R<h+2*x+1
            count+=1
            weighted+=h*h
    assert 314159*(R-1)**2 <= 100000*count <=314160*(R+1)**2
    assert (R-1)**4*count<=weighted<=count*R**4
    print("R",R,"lines",count,"weighted/R^2",round(weighted/R**6,8))
# Test the AC coefficient from raw moments. nH_n equals a sum
# of Gaussian pairings plus all lower raw moment Itô corrections.
# H_n = R^2 V^((n+1)/2) derivative_A E(prod u), n odd, lambda=1.
Z=(0,0,0)
def dot(p,q):return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]
def neg(p):return (-p[0],-p[1],-p[2])
def sub(i,p):return (i[0]-p[0],i[1]-p[1],i[2]-p[2])
def omit(t,i):return t[:i]+t[i+1:]
def W(t):
    if not t:return 1
    return sum(W(omit(t[1:],i)) for i,y in enumerate(t[1:]) if y==neg(t[0]))
R=3;V=R**3
B={x for x in product(range(-R,R+1),repeat=3) if dot(x,x)<=R**2}
N=len(B);assert N==123
D=sum(dot(x,x) for x in B)
def hh(t):
    n=len(t);s=0
    if n==1:return Q(D if t[0]==Z else 0)
    for i,u in enumerate(t):
        rest=omit(t,i)
        if u==Z:s+=D*W(rest)
        for j,v in enumerate(rest):
            r=omit(rest,j)
            if v==neg(u) and j>=i:s+=2*H(r)
            for l,w in enumerate(r):
                if sub(neg(u),v)==w:s-=dot(v,w)*W(omit(r,l))
    return Q(s,n)
H=lru_cache(None)(hh)
def pairs(i):
    for x in B:
        y=sub(i,x)
        if y in B:yield x,y
legs=((1,0,0),(1,1,0),(-2,-1,0))
for a,i in enumerate(legs):
    j,k=omit(legs,a)
    # cubic source via raw M_5, with no cumulant identity in lhs
    raw=sum(hh((p,q,r,j,k)) for p in B for q,r in pairs(sub(i,p)))/(R*R*V)
    chk=6*D+N*sum(dot(x,x) for x in legs)
    chk+=sum(dot(x,x)+dot(y,y)+dot(t,t) for t in (j,k) for x,y in pairs(neg(t)))
    assert raw==Q(chk,R*R*V)
    # derivative_C M4 from direct Wick, remove covariance of disconnected quartic
    # 4 external legs attach 4 internals or 2 internals, with 12 ways per external pair.
    s=0
    for p,q in pairs(i):
        ext=(p,q,j,k)
        pair_terms=sum(W(omit(omit(ext,l),m)) for l,u in enumerate(ext) for m,v in enumerate(omit(ext,l)) if m>=l and v==neg(u))
        s+=dot(p,q)*(6+3*N*pair_terms)
    val=Q(s,R*R*V)
    assert val==Q(6*sum(dot(x,y) for x,y in pairs(i))+12*N*dot(j,k),R*R*V)
    print("R3 leg",i," AC sources",val,-raw,"sum",val-raw)
print("PASS direct stationary moments vs partitions for each leg")
# Exact real finite Volterra check of the difference formula with noncommuting masks and propagation.
# P,Q commute with each other but not with the response kernel.
P=[1,1,0];Qm=[1,0,1]
def mul(x,y):return sum(a*b for a,b in zip(x,y))
def kern(s,l,i,j):return Q((s+3*l+2*i+j+i*j)%7-3,13+l+s)
def run(M):
    v=[];F=[]
    for s in range(6):
        G=[sum(kern(s,l,i,j)*v[l][j] for l in range(s) for j in range(3)) for i in range(3)]
        F.append(G)
        v.append([Q(i==0,s+1)+M[i]*G[i] for i in range(3)])
    return v,F
v,F=run(P);u,_=run(Qm)
w=[[Q(2*i-s+1,5+s) for i in range(3)] for s in range(6)]
z=[None]*6
for l in reversed(range(6)):
    z[l]=[w[l][j]+sum(kern(s,l,i,j)*Qm[i]*z[s][i] for s in range(l+1,6) for i in range(3)) for j in range(3)]
lhs=sum(mul(a,c)-mul(b,c) for a,b,c in zip(u,v,w))
rhs=sum((Qm[i]-P[i])*F[l][i]*z[l][i] for l in range(6) for i in range(3))
assert lhs==rhs and lhs
print("PASS Volterra difference",lhs)

