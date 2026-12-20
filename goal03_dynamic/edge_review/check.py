"""Independent, positive rational upper prices for the original B camera.
Build the complete edge polynomial and contract circular sensor positions.
No calls to velocity, stationary tables, trajectories, or simulation.
"""
from fractions import Fraction as F
from math import factorial, ceil, prod
from itertools import product, combinations
from pathlib import Path
from collections import defaultdict, Counter
import json

here=Path(__file__).resolve().parent
pdir=here.parent
cold=json.loads((pdir.parent/'goal03r3/cold/checked.json').read_bytes(),parse_float=F)
radii=json.loads((pdir/'ten/radii.json').read_bytes(),parse_float=F)['W']
mean=F('0.000001329436915')
assert any(a['name']=='guard.npz' and min(a['mean'])>=mean for a in cold['prices'])
h=F(1,250)
nu=F(1,1000)
K=(9,18,45)
I=range(3)
n=(6,12,24)
P=list(map(F,('.09259','.051257','.02194'))) # goal03r14/physics.py
V={2:F('1.631'),4:F(10500),6:F(170000000)}
scale=10**34
def rt(x,k=2):
    x=F(x)
    assert x>=0 and k>0
    if not x:return F()
    val=ceil(x*scale**k)
    a=0
    b=1<<((val.bit_length()+k-1)//k)
    while b-a>1:
        m=(a+b)//2
        if m**k>=val:b=m
        else:a=m
    assert (b-1)**k<val<=b**k
    return F(b,scale)

def out(x,lo=False):
    y=x*10**23
    k=y.numerator//y.denominator if lo else ceil(y)
    return ('-' if k<0 else '')+str(abs(k)//10**23)+'.'+str(abs(k)%10**23).zfill(23)

def atan(d,n):
    return sum(F((-1)**k,d**(2*k+1)*(2*k+1)) for k in range(n))
pi=F('3.141592653589793238462643383279503')
assert 16*atan(5,25)-4*atan(239,8)<pi
def weight(k,a):
    u=k+3
    v=81-u
    def den(N):
        return sum((-h)**m*sum(u**j*v**(m-j) for j in range(m+1))/factorial(m+1) for m in range(N+1))
    return F(a)/den(29),F(a)/den(28)
w=[weight(k,a) for k,a in zip(K,('-.115','-.195','-.92'))]
def absolute(c):
    return max(abs(sum(a*t for a,t in zip(c,r))) for r in product(*w))
A=[-row[0] for row in w]
lam=[absolute([F(1 if j==i else -1,2) for j in I]) for i in I]
k=sum(A)/2

def gauss(i,p):
    if p==5:g=15*rt(pi)/8
    else:g=factorial(p//2)
    return rt(g,p)*rt(1/(K[i]+F('2.974')))
def wi(i,p):
    return radii[str(max(p,6))]*rt(F(1,2))*rt(F(2,n[i]),p)
def xi(i,p):
    return gauss(i,p)+wi(i,p)
def pair(i,p):
    j,l=[r for r in I if r!=i]
    W=radii[str(max(p,6))]
    return (gauss(j,p//2)*gauss(l,p//2)+gauss(j,p)*wi(l,p)+gauss(l,p)*wi(j,p)
            +W**2/4*rt(F(2,max(n[j],n[l])),p//2))
def flow(i,p):
    return rt(V[p]/(n[i]*2**(p//2-1)),p)
def brown(p,t=1):
    g=3*rt(pi)/4 if p==3 else factorial(p//2)
    return rt(g,p)*rt(2*t*h)
def step(i,p,t=1):
    return brown(p,t)+t*h*flow(i,p)
B=[xi(i,4) for i in I]
b=[xi(i,6) for i in I]
Z=[step(i,6) for i in I]
D=[step(i,4,2) for i in I]

def sensor(stronger):
    # Map each nonempty sensor subset to the signed clean residual monomials.
    table=defaultdict(list)
    for f,i,sgn in product(range(4),I,(1,-1)):
        legs=[(r,f+int((r==i)==(sgn==1))) for r in I]
        for size in (1,2,3):
            for pos in combinations(legs,size):
                table[pos].append((sgn,i,tuple(u for u in legs if u not in pos)))
    result=[F() for _ in I]
    counts=Counter()
    for pos,terms in table.items():
        size=len(pos)
        same=len(set(f for _,f in pos))==1
        counts[(size,same)]+=1
        prices=[]
        for i in I:
            a=[(sgn,dict(m)) for sgn,r,m in terms if r==i]
            if not a:continue
            if len(a)==1:
                m=a[0][1]
                x=prod(B[r] for r in m)
                if stronger and len(m)==1:x=rt(P[next(iter(m))])
                if stronger and len(m)==2 and len(set(m.values()))==1:
                    x=min(x,pair(next(r for r in I if r not in m),4))
            else:
                (s,m),(t,z)=a
                assert s+t==0 and m.keys()==z.keys()
                changed=[r for r in m if m[r]!=z[r]]
                assert all(abs(m[r]-z[r])==2 for r in changed)
                x=sum(D[r]*prod(B[u] for u in m if u!=r) for r in changed)
                if stronger and len(m)==1:x=step(changed[0],2,2)
            prices.append(A[i]*x)
        result[size-1]+=nu**size*sum(prices)**2/32
    assert counts=={(1,True):15,(2,True):15,(2,False):24,(3,False):24}
    return result

def algebra():
    # Check coefficients independently for all basis weights on the full cube
    # of endpoints, with two independent martingale variables per leg.
    import sympy as sp
    x=sp.symbols('x:3')
    y=sp.symbols('y:3')
    m=sp.symbols('m:3')
    r=sp.symbols('r:3')
    d=[y[i]-x[i] for i in I]
    a=[d[i]-(m[i]-r[i])/2 for i in I]
    for target in I:
        w=[int(i==target) for i in I]
        L=[t-sp.Rational(1,2) for t in w]
        orig=decomp=split=0
        for i in I:
            j,l=[z for z in I if z!=i]
            U=x[j]*x[l]
            V=y[j]*y[l]
            orig+=w[i]*(y[i]*U-x[i]*V)
            decomp+=L[i]*d[i]*(U+V)
            T=L[j]*m[j]*x[l]+L[l]*m[l]*x[j]
            S=L[j]*r[j]*y[l]+L[l]*r[l]*y[j]
            split+=L[i]*(U*m[i]-V*r[i]+a[i]*(U+V-d[j]*d[l]))
            split+=(m[i]-r[i])*(T+S)/4+a[i]*(T+S)/2
        assert sp.expand(orig-decomp-prod(d)/2)==0
        assert sp.expand(orig-split)==0

def simple():
    prices=[F(),F(),F(),k*prod(Z)]
    for i in I:
        j,l=[r for r in I if r!=i]
        prices[0]+=h*(lam[i]*B[j]*B[l])**2
        prices[1]+=2*h*lam[i]*b[j]*b[l]*flow(i,6)
        prices[2]+=brown(6)*lam[i]*(Z[j]*b[l]+Z[l]*b[j])
    prices[0]=rt(prices[0])
    return prices

def strong():
    L=Q=R=C=U=T=0
    for i in I:
        j,l=[r for r in I if r!=i]
        # lambda_j + lambda_l = -w_i
        L+=h*(lam[i]*pair(i,4))**2
        Q+=h*h*A[i]**2*P[i]/8
        v=rt(flow(i,2)*flow(i,4)**4,5)
        R+=rt((2*h*lam[i]*pair(i,10)*v)**10,7)
        C+=rt((h*lam[i]*Z[j]*Z[l]*flow(i,6))**6,5)
        def t(p):
            def mode(k):
                if p==3:return rt(P[k]*B[k]**4,6)
                return B[k]
            return brown(p)*rt((lam[j]*mode(l))**2+(lam[l]*mode(j))**2)
        U+=rt((h*flow(i,4)*t(4))**4,3)
        T+=brown(6)*t(3)/2
    return [rt(L+Q),rt(R**7,10),rt(C**5,6),rt(U**3,4),T]

def report():
    algebra()
    answer={'leg_weights_endpoint_absolute_upper':list(map(out,A)),'lambda_absolute_upper':list(map(out,lam)),
            'pair_L2':list(map(out,[pair(i,4) for i in I])),'pair_L5':list(map(out,[pair(i,10) for i in I])),
            'cold_mean_input':out(mean,True)}
    for name,prices,flag in [('baseline',simple(),False),('improved',strong(),True)]:
        noise=sensor(flag)
        M=sum(prices)**2+sum(noise)
        ans=dict(clean_terms=list(map(out,prices)),clean_rms=out(sum(prices)),sensor_second=list(map(out,noise)),M2=out(M),KL_lower=out(2*mean**2/M,True))
        answer[name]=ans
    return answer
if __name__=='__main__':
    assert __debug__
    print(json.dumps(report(),indent=2))
