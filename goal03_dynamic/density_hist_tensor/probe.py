"""Analytic cost pilot. All numerical output is floating and diagnostic."""
from pilot import *
from math import factorial
import math
def fourth_bound(parts,parts2=None):
    # Four blocks with Frobenius-only bounds. Return Eγ||x||²||y||².
    if parts2 is None:parts2=parts
    sum0=0.
    for a,b,c,d in cartesian(parts,parts,parts2,parts2):
        if (a+b+c+d)%2:continue
        T=0
        for i in range(min(a,b)+1):
            s=(c+d-a-b+2*i)//2
            if not 0<=s<=min(c,d):continue
            for j in range(min(a-i,c-s)+1):
                k=a-i-j;l=c-s-j;m=b-i-l
                if min(k,l,m)<0:continue
                T+=1/prod(fac(p)for p in (i,j,k,l,m,s))
        sum0+=T*math.sqrt(parts[a]*parts[b]*parts2[c]*parts2[d]*prod(fac(p)for p in(a,b,c,d)))
    return sum0
def scalar():
    V=lambda n:sum(comb(n,j)*F('1.974')**(n-j)*F(-1,2)**j*high(2*j,trace) for j in range(n+1))
    u=sum(K[i]/q[i] for i in q)/3
    Y=lambda n:prod(2*j+1 for j in range(1,n//2+1))*u**(n//2)
    W=lambda n:F(fac(n),2**(n//2)*fac(n//2))
    def up(A):return (float(A(8))+float(sigma)*(float(A(16))-float(A(8))**2)**.5)**.25
    return tuple(map(up,(V,Y,W)))
@cache
def h2(i,j):
    return float(hess(i,neg(j)))
def audit(cam,s,bit,budget,rho=1.4):
    b=coefficients(cam,s,bit);O=obs(cam);k=8
    R=Counter();dev=Counter()
    for a,l in cartesian(O,repeat=2):
        T=source(cam,s,b,a,l)
        if a==neg(l):R.update(T)
        for h,v in T.items():
            dev[len(h)]+=float(v)**2*prod(fac(n)for n in Counter(h).values())/prod(float(q[i])for i in h)
    sig=Counter()
    for h,v in R.items():sig[len(h)]+=float(v)**2*prod(fac(n)for n in Counter(h).values())/prod(float(q[i])for i in h)
    d=Counter();j1=j2=0.
    for a,v in b.items():
        for i,m in v.items():
            t=diff(a,i)
            d[t]+=m*m*q[i]
            j1+=float(m*m/(2*q[i]*q[t]))
            j2+=float(K[i]*m*m/(2*q[i]*q[t]))
    j0=float(sum(v/q[a]for a,v in d.items()))
    sd=float(sum(2*v*v/q[a]**2 for a,v in d.items()))**.5
    gamma=float(R[()]);del sig[0]
    sg=float(sigma)
    tag='plus'if s==1 else'minus'
    xx={int(u):4*float(v)for u,v in read('density_history_schmidt/checked')[cam][tag]['ranks'].items()}
    xm=xx.pop(0)**.5
    xu=xm
    xl=xm
    ns=sg*fourth_bound(xx,sig)**.5
    nr=gamma*(xl-32/27*budget/k**2)
    print(cam,s,'gamma',xm,gamma,'num ignoring covariance and some tails',nr,'std penalty',ns)
    noise=sum(dev.values())
    noise+=sg*max(0,fourth_bound(dev)-noise**2)**.5
    V,Y,W=scalar()
    D=W*(j1**.5*V**.5+.04*j2**.5*Y**.5)**2/rho
    J=(j0*xu+sd*(1+sg*14**.5)**.5*budget**.5)*.5*(rho+1/rho)
    JD=D*budget**.5
    jg=(J**.5+JD**.5)**2
    print('G,J,Jd,jg',noise,J,JD,jg,'8th',scalar())
    T=0;L=0
    for a,r in b.items():
        for c,q0 in b.items():
            for i,m in r.items():
                for j,n in q0.items():
                    yi=diff(a,i);yj=diff(c,j)
                    z=(fac(4)+sg*(fac(8)-fac(4)**2)**.5)**.25 if yi in (yj,neg(yj))else(4+sg*(576-16)**.5)**.25
                    t=float(abs(m*n))*h2(i,j)*z/math.sqrt(float(q[yi]*q[yj])*rho)
                    if c==neg(a):T+=t
                    L+=t
    hist=k/2*budget**.25
    print('hess',T,L,'loss',hist*(T/2+L),'ideal debit',nr**2/(1.5*jg+noise*4+hist*(T/2+L)),flush=True)
if __name__=='__main__':
    audit('A',1,1,.659)
    audit('A',-1,1,1.217)
