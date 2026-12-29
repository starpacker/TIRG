"""Check time-averaged score budgets with exact rational enclosures, adapted from r4/conditional/check.py."""
from fractions import Fraction as F
from math import isqrt
S = 10**12
pi_low = F("3.14159")
n = F("4.189")
c = F(1,18)-F(".0972")/16
def up(x):
    assert x>=0
    return F(isqrt(x*S*S//1)+1,S)
def show(x):
    return x*10**6//1

def sums(cap, M):
    a=g=0
    for i in range(1,M+1):
        h=F(9*i*i,M*M)
        v=4*pi_low*(i**3-(i-1)**3)/(3*M**3*cap(h))
        a+=v*S//1
        g+=v*(i-1)**2*S//(M*M)
    return F(a,S),F(g,S)

def feedback(t,U,M):
    Z=6*(t+U)
    gu=(n+t*t/(4*c))/8
    j=g=0
    for _ in range(5):
        u=min(9*t,Z)
        assert j<Z
        Y=(18*n+18*t*u-u*u-(162-F("5.613")*up(Z-j))*g)/(1-F(".01215"))
        assert Y>0
        j,g=sums(lambda h: (h+U+up((h+U)**2+Y/36+F(".0144")*h*gu))/2,M)
    return j,g,Y

def check_lambda(t,L):
    j,g,Y=feedback(t,L,1024)
    d=6*(t+L)-j
    B=9*t-F(3,2)*j
    assert B>=0 and d>0 and Y>=F(4,3)*max((9*L)**2,B**2)
    gap=(F("5.6118")*g)**2-d*(Y+4*max((9*L-d)**2,(B-d/2)**2))
    assert gap>0
    print("Lambda",t,L,*(show(s) for s in [j,g,gap]))

def static(t,L,threshold):
    check_lambda(t,L)
    points=sorted({L,F(".11"),F(".12"),F(".16"),F(".2"),F(".3"),F(".45"),F(".7")})
    for l,u in zip(points,points[1:]):
        if l<L: continue
        a=feedback(t,u,512)[0]
        d=-3*t/4+l/4+a/8
        print("static",t,l,u,show(a),show(d))
        assert d>threshold
    assert -3*t/4+points[-1]/4>threshold


if __name__=="__main__":
    def atan_bounds(q):
        x=sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(12))
        return x,x+F(1,25*q**25)
    a,b=atan_bounds(5)
    e,f=atan_bounds(239)
    assert pi_low<16*a-4*f and 4*(16*b-4*e)/3<n
    assert F("0.0144") == 4*F("0.0972")/27
    assert F("5.6118")**2 < 18**2*F(".0972") < F("5.613")**2
    print("All final J, g, gap and floor values multiplied by 10^6, rounded down")
    static(F(".20"), F(".10"), F(".011"))
    static(F(".21"), F(".09"), F(".002"))
