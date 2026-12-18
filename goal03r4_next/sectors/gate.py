"""Original 123-real-coordinate gate on fixed analytic fields, no proposals drawn."""
from fractions import Fraction as F
from itertools import product
from mpmath import iv
iv.dps=60
def rat(v):return iv.mpf(v.numerator)/v.denominator
zero=(0,0,0)
h,g=F(1,1000),F(1,50)
k1,k2,k3,k4=(1,0,0),(1,1,0),(1,2,0),(-2,-1,0)
def neg(k):return tuple(-i for i in k)
def dot(k,l):return sum(i*j for i,j in zip(k,l))
def q(k):return 1+9*dot(k,k)
modes=[k for k in product(range(-3,4),repeat=3) if q(k)<=82]
assert len(modes)==123
def pair(x,y):return sum(v*y.get(neg(k),0) for k,v in x.items())
def mult(x,y,force=False):
    z={}
    for k,v in x.items():
        for l,u in y.items():
            a=tuple(i+j for i,j in zip(k,l))
            z[a]=z.get(a,0)+u*v*(-9*dot(k,l) if force else 1)
    return z
def grad(x):
    s=mult(x,x)
    c=mult(x,s)
    f=mult(x,x,True)
    H=sum(q(k)*v*v for k,v in x.items())/2+pair(s,s)/24
    return {k:q(k)*x.get(k,0)+F(1,6)*c.get(k,0) for k in modes},{k:f.get(k,0) for k in modes},H
def logs(x,y):
    G,W,H=grad(x)
    z={k:y.get(k,0)-x.get(k,0)+h*G[k] for k in modes}
    a=g*g*h*pair(W,W)/4
    s=g*pair(W,z)/2
    assert W[zero]==sum((q(k)-1)*v*v for k,v in x.items())
    return -H-pair(z,z)/(4*h),a,s
def prop(x,y):
    p,a,s=logs(x,y)
    b=logs(y,x)[0]
    gate=min(F(0),b-p)
    assert p+gate==b+min(0,p-b)
    alpha=iv.exp(rat(gate))
    if a>F(15,2):return alpha,iv.mpf(0),iv.mpf(0)
    w=F(1)
    for i in range(210,0,-1):w=1+s*w/i
    weight=iv.exp(-rat(a))*rat(w)
    accepted,rejected=weight*alpha,weight*(1-alpha)
    assert abs(accepted+rejected-weight)<iv.mpf('1e-53')
    assert weight>0 and rejected>=0
    return alpha,accepted,rejected
def flip(x):return {k:(1 if k[0]%2 else -1)*v for k,v in x.items()}
if __name__=='__main__':
    assert __debug__
    x={i:v for k,v in zip((zero,k1,k2,k3,k4),map(F,['.15','.24','.13','.08','.11'])) for i in (k,neg(k))}
    y={k:v*F(3,2) for k,v in x.items()}
    z={k:v*100 for k,v in x.items()}
    assert all(flip(x)[k]==x[k] for k in [k1,k2,k3]) and flip(x)[k4]==-x[k4]
    for l,r in [(x,y),(y,x),(z,y)]:
        p,a,s=logs(l,r)
        assert logs(flip(l),flip(r))==(p,a,-s)
        gate,acc,rej=prop(l,r)
        if l==x:assert gate<1 and rej>0 and acc>0
        if l==y:assert gate==1 and rej==0
        if l==z:assert a>F(15,2) and acc==rej==0
        print('action, score, alpha, accepted, rejected multipliers',float(a),float(s),*[float(f.b) for f in (gate,acc,rej)])
