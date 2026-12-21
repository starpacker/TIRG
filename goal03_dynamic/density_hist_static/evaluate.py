"""Comparison of zero-column choices in the hidden Poisson primitive."""
from pilot import *
from functools import cache
from math import perm
def seed(B):
    C={}
    for a,b in product(B,repeat=2):
        for sign in (-1,1):
            for i in range(min(a,b)+1):
                C[a,b,i,sign]=sum(x*B[b][i].get(sign*p,0)for p,x in B[a][i].items())
    Y=Counter()
    for a,b,c,d in product(B,repeat=4):
        if (a+b+c+d)%2:continue
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j;m=(a+b+c+d)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                z=min(C[a,b,i,-1]*C[c,d,s,-1],C[a,c,j,1]*C[b,d,r,1],C[a,d,l,1]*C[b,c,m,1])
                n=prod(fac(t)for t in (a,b,c,d))//prod(fac(t)for t in (i,j,l,m,r,s))
                Y[a+c-2*j]+=n*sq(z)
    return [Y[j]for j in range(max(Y)+1)]
def fock4(B):
    t=max(B);width=4*t
    M=[[F()]*(width+1)for _ in range(width+1)]
    for d,x in B.items():
        r=[max(y.values())for y in x]
        for n in range(width+1-d):
            p=sum(comb(d,a)**2*fac(a)*perm(n,d-a)*r[d-a]for a in range(d+1))
            M[n+d][n]+=sq(p);M[n][n+d]+=sq(p)
        for n in range(3*t+1):
            for a in range(1,min(d,n+1)):
                m=n+d-2*a
                M[m][n]+=comb(d,a)*sq(perm(n,a)*perm(m,d-a)*r[a])
    Z=seed(B)
    y=[sq(v)for v in Z]+[F()]*(width+1-len(Z))
    for _ in range(2):y=[sum(x*z for x,z in zip(r,y)) for r in M]
    v4=sum(Z)
    v8=min(sum(x*x for x in y),fock.rbound(B))
    return float(v4)**.25,float(v8)**.125,float(v4+sigma*sq(v8-v4**2))**.25
def variant(dll,s,k,A,B,c=F()):
    z=H.O
    M=pol('A',s,k,True)[0]
    M[k,]=B
    M[tuple(sorted((z,k)))]=A/2
    r={tuple(sorted((z,k))):(-F('.824')-q[z]*B)/2,
       tuple(sorted((z,z,k))):(-F('0.5')-q[z]*A)/3}
    assert not dll.shift(len(r),rec(r))
    C=bank0(dll,M,{},k,c)
    print(s,k,float(A),float(B),float(c),fock4(C),flush=True)
if __name__=='__main__':
    with engine()as dll:
        for k in view('A')[:1]:
            for a,b in [(0,0),(-.168,-.277),(-.077,-.2),(-.035,-.2),(-.06,-.22),(-.07,-.26),(-.11,-.23),(-.08,-.24)]:
                variant(dll,1,k,F(str(a)),F(str(b)))
