"""Independent late dual. Integer arithmetic on the full grid, positive gamma series."""
from fractions import Fraction as F
from math import isqrt,ceil,factorial as fac
from pathlib import Path
import json
import numpy as np
assert __debug__
base=Path(__file__).resolve().parent.parent
P=10**100
N=10**24

def atan(x,m):
    return sum(F((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(m))
plo=16*atan(5,90)-4*atan(239,27)
phi=16*atan(5,91)-4*atan(239,26)
def lowerroot(x):
    return F(isqrt((x*P*P)//1),P)
def upperroot(x):
    return lowerroot(x)+F(1,P)
def rr(x):
    return isqrt(ceil(x*N*N)-1)+1 if x else 0

def series(s,x):
    # Normalized lower incomplete gamma series; s=0 gives exp(x).
    assert 0<=x<=70
    l,h=P,2*P
    for j in range(400,0,-1):
        z=x/(s+j)
        l=P+(l*z.numerator)//z.denominator
        h=P-((-h*z.numerator)//z.denominator)
    return F(l,P),F(h,P)
def gam(s):
    if s.denominator==1:return (F(fac(int(s)-1)),)*2
    j=int(s)
    y=F(fac(2*j),4**j*fac(j))
    return y*lowerroot(plo),y*upperroot(phi)

def tail(x,d,k):
    v=F(d,2)
    s=v+F(k,2)
    a=(F('2.974')+(9 if d==6 else 0))/2
    t=a*x*x
    # E[Y^k;Y>x] = [Gamma(s) - t^s exp(-t)/s * series]/[a^(k/2) Gamma(v)].
    slo,shi=series(s,t)
    elo,ehi=series(F(),t)
    g,h=gam(s)
    m,n=gam(v)
    y=t**int(2*s)
    lower=(g-upperroot(y)*shi/(elo*s))/(upperroot(a**k)*n)
    upper=(h-lowerroot(y)*slo/(ehi*s))/(lowerroot(a**k)*m)
    assert 0<=lower<=upper
    return lower,upper

def grid(d,c):
    w=[F() for i in range(c+1)]
    rows=[(tail(F(i,10),d,0),tail(F(i,10),d,1)) for i in range(c+1)]
    for j in range(c):
        (l,h),(a,b)=rows[j]
        (m,n),(g,o)=rows[j+1]
        w[j]+=(j+1)*(h-m)-10*(a-o)
        w[j+1]+=10*(b-g)-j*(l-n)
    assert min(w)>=0
    return [ceil(x*N) for x in w],tail(F(c,10),d,12)[1]/F(c,10)**12

def lattice():
    s=[F()]
    for dx,until in [(F('.04'),1),(F('.06'),4),(F('.1'),8),(F('.25'),16),(F('.5'),32)]:
        while s[-1]<until:
            s.append(s[-1]+dx)
        assert s[-1]==until
    tangent=[]
    for j in range(len(s)-1):
        center=0 if j==0 else (s[j]+s[j+1])/2
        slope=sum(c*p*center**(p-1) for p,c in fees.items())
        intercept=sum(c*(1-p)*center**p for p,c in fees.items())
        tangent.append((slope,intercept))
    h=[min(u*x+v for u,v in tangent[max(0,j-1):j+1]) for j,x in enumerate(s)]
    assert h[0]==0 and s[-1]==32
    return s,h

def price():
    # Each entry is bounded from above by X*Y - lower_penalty in units N^(-2).
    # Object dtype forces unbounded integer products.
    s,h=lattice()
    G,V=grid(1,60)
    Z,U=grid(6,34)
    last=40**11*(U+V)
    top=np.zeros((61,35),dtype=object)
    steps=list(range(0,101))+list(range(102,201,2))
    g=[j*(N//10) for j in range(61)]
    for i,j in zip(steps,steps[1:]):
        a,b=F(i,200),F(j,200)
        X,Y,Q=[],[],[]
        for r,m in zip(s,h):
            v=rr((1-a*a)*r*r)
            X.append([-(-((x+v)**9)//N**8) for x in g])
            y=int(b*r*N)
            assert F(y,N)==b*r
            # (z+rb)^(3/2)/6^(3/4) rounded up to N^(-1).
            Y.append([isqrt(isqrt(((y+z*(N//10))**6-1)//(216*N**2)))+1
                      if y or z else 0 for z in range(35)])
            Q.append((m*(1+9*(b if m<0 else a)**2)*N*N)//1)
        # Keep native Python ints even when all entries vanish in a slice.
        X=np.array(X,dtype=object)
        Y=np.array(Y,dtype=object)
        P=np.array(Q,dtype=object)
        assert type(X[0,0]) is int and type(Y[0,0]) is int
        block=X[:,:,None]*Y[:,None,:]-P[:,None,None]
        top=np.maximum(top,block.max(axis=0))
    integral=F(sum(G[i]*Z[j]*top[i,j] for i in range(61) for j in range(35)),N**4)
    return integral,last

fees={6:F(2100),10:F(3),14:F('.0005')}
def fmt(x):
    d=ceil(x*10**19)
    return str(d//10**19)+'.'+str(d%10**19).zfill(19)
def main():
    ref=json.loads((base/'late_cv'/'fallback.json').read_bytes())
    actual=json.loads((base/'channel'/'rates.json').read_bytes())
    assert actual['shift']=='1'
    fee=sum(w*F(actual['bounds'][str(p)]['cost']) for p,w in fees.items())
    a,b=price()
    v=fee+a+b
    z=ceil(v*v*N**3)
    l=0
    h=100*N
    while h-l>1:
        m=(l+h)//2
        if m**3>=z:h=m
        else:l=m
    assert h**3>=z
    report=dict(channel_charge=fmt(fee),dual_integral=fmt(a),tail=fmt(b),
                moment_upper=fmt(v),L_three_halves_upper=fmt(F(h,N)))
    assert all(F(report[k])<=F(ref[k]) for k in report),report
    return report

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
