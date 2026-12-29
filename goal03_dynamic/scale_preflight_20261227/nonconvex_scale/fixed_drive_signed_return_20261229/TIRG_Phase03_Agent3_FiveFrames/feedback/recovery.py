"""Signed mean + radial test at fixed drive. Integer upper roots, rational endpoints."""
from fractions import Fraction as F
from math import isqrt

B = 10**14
N = 4096
n = F("4.189")
pi = F("3.14159")
am = F("5.6118")
ap = F("5.613")
den = 1-F(".01215")
assert am**2 < 18**2*F(".0972") < ap**2

def floor(x):
    return F((x*B)//1, B)

def ceil(x):
    return -floor(-x)

def root(x):
    return F(1+isqrt(int(B*B*x)), B)

def fisher(t, L):
    # For all subsequential limits with tau>=-t, Lambda<=L.
    Z = 6*(t+L)
    g = ceil((n+t*t/(4*(F(1,18)-F(".0972")/16)))/8)
    u = min(9*t, Z)
    base = 18*n+18*t*u-u*u
    j = b = F(0)
    for _ in range(7):
        assert Z>=j and 162-ap*root(Z-j)>0
        Y = ceil((base-(162-ap*root(Z-j))*b)/den)
        assert Y>0
        # p=upper endpoint i/N.  With H=(9p^2+L)*D exact,
        # sqrt(H^2+(Y/36+.0432*9p^2*g)*D^2) rounds up.
        D = N*N*L.denominator
        yy = -((-Y*D*D/36)//1)
        gg = -((-F(".3888")*g*D*D/(N*N))//1)
        w = 4*pi.numerator*2*D*B
        z = 3*pi.denominator*N**3
        sj = sb = 0
        for i in range(1,N+1):
            H = 9*i*i*L.denominator + L.numerator*N*N
            r = isqrt(H*H+yy+gg*i*i)+1
            v = w*(3*i*i-3*i+1)//(z*(H+r))
            sj += v
            sb += v*(i-1)**2
        j = F(sj,B)
        b = F(sb,B*N*N)
    return Z,j,b,base,Y,ceil((L+root(L*L+Y/36))/2)

def prove(t,L,r):
    Z,j,b,base,Y,c=fisher(t,L)
    dmax=Z-j
    assert dmax>0 and 162-ap*root(Z)>0
    y=(base-162*b)/den
    k=r/2+2*j/r
    def upper(d,s):
        x=(ap if s==1 else am)*b/(2*r*den)
        x+=2*(9*L-d if s==1 else F(3,2)*j+d/2-9*t)
        return r*d/2+y/(2*r)+max(0,s*x)**2/(4*k)
    fee=max(upper(d,s) for d in (F(0),dmax) for s in (1,-1))
    margin=am*b-fee
    print("tau, Lambda, r, margin (micro)",-t,L,r,margin*10**6//1)
    assert margin>F(".001")

for t,L,r in [
    (310,4,332),(300,17,325),(290,30,319),(280,42,313),(250,76,302),
    (200,125,294),(150,161,309),(100,185,366),(75,196,418),(0,231,600)]:
    prove(F(t,1000),F(L,1000),F(r,100))

# Uniform conditional force constraints with tau>=-.25.
t=F(1,4)
for i,k in [(76,77),(77,82),(82,95),(95,140)]:
    L,H=F(i,1000),F(k,1000)
    Z,j,b,base,Y,c=fisher(t,H)
    print("Lambda interval, c upper, force lower (micro)",L,H,-(-10**6*c//1),10**6*L**2/c//1)
    assert L*L/c>F(".0190")
l=F(".14")
Y=(18*n+81*t*t)/den
assert l*l/((l+root(l*l+Y/36))/2)>F(".0190")
print("all signed recovery and conditional variance tests passed")
