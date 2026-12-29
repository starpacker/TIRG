"""Directional score projection, exact down-rounding of algebraic Riemann bounds."""
from fractions import Fraction as F
from math import isqrt
S=10**12
Q=lambda x:F(str(x))
def up(x):
    assert x>=0
    return F(isqrt(x*S*S//1)+1,S)
def down(x):
    return F(x*S//1,S)
def show(x):return x*10**6//1
p=Q(3.14159)
def floor_pair(L,Y,G,M):
    # continuum limit; K=9 |k/R|^2
    j=g=0
    for i in range(1,M+1):
        h=F(9*i*i,M*M)
        cap=(h+L+up((h+L)**2+Y/36+Q(.0432)*h*G))/2
        b=4*p*(i**3-(i-1)**3)/(3*M**3*cap)
        j+=b*S//1;g+=b*(i-1)**2*S//(M*M)
    return F(j,S),F(g,S)
def certify(t,L,M=1024):
    assert L>0
    n=Q(4.189)
    z=6*(t+L)
    c=F(1,18)-Q(.0972)/16
    gu=(n+t*t/(4*c))/8
    j=0;g=F(0)
    for _ in range(5):
        u=min(9*t,z)
        assert j<z
        Y=(18*n+18*t*u-u*u-(162-Q(5.613)*up(z-j))*g)/(1-Q(.01215))
        assert Y>0
        j,g=floor_pair(L,Y,gu,M)
    d=z-j
    assert d>0
    B=9*t-F(3,2)*j
    # d'[Y+4(b-c d')^2] increasing on [0,d], both cases
    assert Y>=F(4,3)*max((9*L)**2,B**2)
    top=d*(Y+4*max((9*L-d)**2,(B-d/2)**2))
    gap=(Q(5.6118)*g)**2-top
    print(t,L,show(j),show(g),-show(-Y),show(gap))
    return gap
if __name__=='__main__':
    print('mass depth, Lambda lower, J lower, Gs lower, Y upper, strict contradiction gap. Last four times 1e6.') 
    for t,L in [(.29,.002),(.28,.015),(.25,.05),(.2,.10),(.15,.14),(.1,.17),(.075,.18),(0,.22)]:
        assert certify(Q(t),Q(L))>0

