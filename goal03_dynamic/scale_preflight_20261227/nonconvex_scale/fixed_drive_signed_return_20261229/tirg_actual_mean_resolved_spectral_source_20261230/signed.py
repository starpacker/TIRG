"""Certified lower bounds for the zero-mode secant without a sign hypothesis.

Only integer and Fraction arithmetic. No random numbers, samples or input files.
The 1024 bins bound the finite R >= 100000 3D spectral sums by geometric cell volumes.
"""
from collections import Counter
from fractions import Fraction as F
from math import isqrt

Q = lambda x: F(str(x))
SCALE = 10**12
M = 1024
E = F(1,100000)
SHRINK = 1-2*E
EPS = Q('.98785')
N = Q('4.189')
API = Q('3.14159')
ALO, AHI = Q('5.6118'), Q('5.613')
TA = Q('.0972')
assert ALO**2 < 18**2*TA < AHI**2
assert Q('.0144') == 4*TA/27 and EPS == 1-TA/8
def atan_bounds(m):
    a=sum(F((-1)**i,(2*i+1)*m**(2*i+1)) for i in range(8))
    return a, a+F(1,17*m**17)
l,h=atan_bounds(5)
x,y=atan_bounds(239)
assert API < 16*l-4*y < 16*h-4*x
assert 4*(16*h-4*x)*(1+E)**3/3<N


def ceil(x):
    return -((-x.numerator)//x.denominator)

def root(x):
    assert x >= 0
    return F(isqrt(x*SCALE*SCALE//1)+1,SCALE)

def grid(gu):
    result=[]
    for i in range(1,M+1):
        h=9*(F(i,M)+2*E)**2
        weight=8*API*SHRINK**3*SCALE**2*(i**3-(i-1)**3)//1
        result.append((ceil(h*SCALE),ceil(Q('.0144')*gu*h*SCALE**2),weight,(i-1)**2))
    return result,3*M**3,M*M,SHRINK**2

def lattice(R):
    sites=range(-R,R+1)
    hist=Counter(x*x+y*y+z*z for x in sites for y in sites for z in sites if x*x+y*y+z*z<=R*R)
    n=F(sum(hist.values()),R**3)
    assert hist.pop(0)==1
    def exact_grid(gu):
        result=[]
        for r2,mass in sorted(hist.items()):
            h=F(9*r2,R*R)
            weight=2*mass*SCALE*SCALE
            result.append((ceil(h*SCALE),ceil(Q('.0144')*gu*h*SCALE**2),weight,r2))
        return result,R**3,R**2,1
    return n,exact_grid

def floor_pair(data,l,y):
    # Denominator rounded up, numerator down. 2*cap on scale 10^12.
    L=ceil(l*SCALE)
    Y=ceil(y*SCALE**2/36)
    cells,vol,den2,ratio=data
    j=g=0
    for h,u,num,p in cells:
        x=h+L
        den=vol*(x+isqrt(x*x+u+Y)+1)
        term=num//den
        j+=term
        g+=term*p//den2
    return F(j,SCALE),F(g,SCALE)*ratio

def certify(t,D,width=Q('.005'),R=None):
    assert 0 <= t <= Q('.26') and D > 0
    n,make_grid=(N,grid) if R is None else lattice(R)
    gu=(n+t*t/(4*(F(1,18)-TA/16)))/8
    cells=make_grid(gu)
    # Start at zero, so the result needs no prior power bound.
    x=F(0)
    count=kept=0
    worst=F(100)
    while x < 6*(D+t):
        count+=1
        hi=min(x+width,6*(D+t))
        H=18*(D+t)-3*x
        l=D+H/6
        Z=6*(l+t)
        assert Z == x+4*H/3 and AHI*root(Z) < 162
        u=min(9*t,Z)
        A=18*n+18*t*u-u*u
        j=g=F(0)
        for _ in range(6):
            y=(A-(162-AHI*root(Z-j))*g)/EPS
            assert y > 0
            j,g=floor_pair(cells,l,y)
            if j>hi:
                break
        if j<=hi:
            kept+=1
            d=hi-j
            c=AHI*g/EPS
            Yp=(A-162*g)/EPS+c*c/(16*j)
            assert Yp>0
            p=Q('.38')
            K=(1+p)*Yp+(Z+H/p)**2/4
            B1=18*D*root(4*H/3)+root(d*K)
            B2=18*D*c/(8*j)+root((d+(18*D)**2/(4*(1+p)*j))*K)
            Kminus=(1+p)*(A-162*g)/EPS+(Z+H/p)**2/4
            neg=max(0,2*d-18*D)
            B3=neg*root(4*H/3)+root(d*Kminus)
            B4=root((d+neg**2/(4*(1+p)*j))*Kminus)
            gap=ALO*g-2*(H/3)*root(H/3)-max(min(B1,B2),min(B3,B4))
            if gap<worst:
                worst=gap
                arg=x
        x=hi
    print('R',R if R else '>=100000','t',t,'D',D,'bins',count,'tested',kept,
          'min gap (floor x1e6)',worst*10**6//1 if kept else '-',
          'at',arg if kept else '-',flush=True)
    return worst

if __name__=='__main__':
    pairs=[('.26','.002'),('.25','.011'),('.24','.015'),('.20','.040'),
           ('.15','.065'),('.10','.10'),('.05','.135'),('0','.17')]
    for r in (3,4,5,6,7,8,10,12):
        D={4:Q('.003'),5:Q('.008')}.get(r,Q('.010'))
        assert certify(Q('.25'),D,R=r) > 0
    for t,d in pairs:
        assert certify(Q(t),Q(d)) > 0







