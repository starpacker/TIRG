"""Exact terminal mean and hidden-energy certificates for the original M1.
Python standard library only. Run without -O. No trajectory input.
"""
from fractions import Fraction as F
from math import isqrt

def down(x, m=10**16):
    return F((x*m).__floor__(), m)

def up(x, m=10**16):
    return -down(-x, m)

def root(x, m=10**12):
    assert x >= 0
    return F(isqrt((x*m*m).__floor__()),m)

class I:
    """Rational intervals rounded outwards."""
    def __init__(self, x, y=None):
        if isinstance(x,I):
            self.lo,self.hi = x.lo,x.hi
        else:
            self.lo,self.hi = down(F(x)),up(F(x if y is None else y))
        assert self.lo <= self.hi
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,z):
        z=I(z)
        return I(self.lo+z.lo,self.hi+z.hi)
    __radd__=__add__
    def __sub__(self,z):
        return self+(-I(z))
    def __rsub__(self,z):
        return -self+z
    def __mul__(self,z):
        z=I(z)
        vals=[x*y for x in (self.lo,self.hi) for y in (z.lo,z.hi)]
        return I(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(self,z):
        z=I(z)
        assert z.lo>0
        return self*I(1/z.hi,1/z.lo)
    def __rtruediv__(self,z):
        return I(z)/self
    def norm(self):
        return max(abs(self.lo),abs(self.hi))

def riccati(p,E):
    # Prove 2 f' - f^2 + sum(p_i x^i) >= E by an integer grid.
    m=4096
    h=10**14
    scale=10**14
    P=[None]+[int(((a.lo+a.hi)*scale/2).__floor__()) for a in p]
    err=sum((a-F(P[j],scale)).norm()*8**j for j,a in enumerate(p,1))
    curvature=sum(a.norm()*j*(j-1)*8**(j-2) for j,a in enumerate(p,1) if j>=2)
    assert 8*(512*p[-1].lo-64*p[2].norm()-8*p[1].norm()-p[0].norm())>0>E
    target=((E+err+curvature/(8*m*m))*scale*m**4).__ceil__()
    def pot(i):
        return ((P[4]*i+P[3]*m)*i+P[2]*m*m)*i*i+P[1]*m**3*i
    def rhs(i):
        return ((target-pot(i))*h*h+scale*m**4-1)//(scale*m**4)
    f=0
    a=rhs(-8*m)
    step=2*m*h
    for i in range(-8*m+1,8*m+1):
        b=rhs(i)
        k=(a+f*f+step-1)//step
        for _ in range(20):
            kk=(b+(f+k)**2+step-1)//step
            if kk<=k:
                break
            k=kk
        assert step*k>=a+f*f and step*k>=b+(f+k)**2
        f+=k
        a=b
    assert f<=0

a=I('0.311769145362397','0.311769145362399')
C=F(243,20000)
assert a.lo**2 < 8*C < a.hi**2
# Machin formula, alternating remainders.
def arctan_inv(n):
    def s(k):
        return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(k))
    return I(s(16),s(17))
pi=16*arctan_inv(5)-4*arctan_inv(239)
n=4*pi/3

def shells(beta,lam,zs,qs,N=384):
    J=g=I(0)
    U=[I(0) for _ in range(4)]
    T=U.copy()
    rows=[]
    for j in range(N):
        l,r=F(j,N),F(j+1,N)
        k=((l+r)/2)**2
        y0=lam/2-beta
        y=9*k+y0
        om=root(y*y+y*zs/3+qs/36,10**8)
        d=down(2/(y+om+zs/6),10**8)
        assert om>0 and d>0
        moments=[4*pi*((r**j-l**j)/j) for j in (3,5,7,9)]
        rows.append((l*l,om,d,moments[0]))
        J+=moments[0]*d
        g+=moments[1]*d
        h=om+y0
        for vec,i in ((U,0),(T,1)):
            u,v,w=moments[i:i+3]
            vals=[(h*h*u+18*h*v+81*w)/4,(h*u+9*v)/12,u/144,8*C*v/3]
            for t in range(4):
                vec[t]+=vals[t]*(d*d/om)
    B=[v/(J*J) for v in U]
    H=[2*g-T[0]]+[-v for v in T[1:]]
    return J,g,B,H,rows

def certificate(args):
    beta,lam,gamma,b,zs,qs,E,qmin=map(F,args.split())
    J,g,B,H,rows=shells(beta,lam,zs,qs)
    l=B[3]-18*a*b-162*gamma
    r=l/(1-H[3])
    assert r.hi<0 and (r+162*gamma).hi<0
    p=[(18*beta+18*lam)*b-18*a*gamma*g,
       -B[1]-(18*beta+9*lam)*gamma-r*H[1]+2*C*gamma*zs,
       I(-b),-B[2]+(1-C)*gamma-r*H[2]]
    E0=B[0]+18*n*gamma+r*H[0]+C*gamma*zs**2
    T=F(0)
    for k,om,d,volume in rows:
        w=1/(J*J)-r*k
        T+=volume.lo*d*root(w.lo/(18*gamma*om))
    alpha=gamma/(2*b)
    c0=(E-E0.hi)/(18*lam*b)
    q=c0+2*alpha*T
    print('beta', beta,'P', [float(down(t.lo,10**8)) for t in p],
          'E', E, 'c0 >=', down(c0,10**6), 'alpha',alpha,
          'T >=',down(T,10**6),'q >=',down(q,10**6))
    assert q>qmin
    riccati(p,E)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    certificate('.15625 .131 .306 .670 3.09 12 -1.352 .05')
    certificate('.234 .103 .203 .491 3.2 18.1 -1.443 -.40')
    print('All terminal inequalities certified.')
