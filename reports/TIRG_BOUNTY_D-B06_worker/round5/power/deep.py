"""Window action check. Integer radial sums adapted from r4/moments/signed.py."""
from functools import lru_cache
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

def certify(t,D):
    data=grid((N+t*t/(4*(F(1,18)-TA/16)))/8)
    @lru_cache(None)
    def table(i,k):
        return floor_pair(data,F(i,500),F(k,8))
    n=0;best=100;deep=0
    def gap(l,h,v,w,sign):
        nonlocal n
        n+=1
        v=max(v,l*l)
        if v>w:return 100
        h=min(h,root(w))
        p=w
        X=6*(D+t)-v/3+min(h*h,v)/12
        if X<0:return 100
        z=min(9*t,6*(D+t)+2*p/3+h*h/12)
        A=18*N+18*t*z-z*z
        i=ceil(500*(D+p/9+h*h/72))
        m=AHI*h if sign==1 else -ALO*l
        j=g=0
        for _ in range(6):
            Y=(A-(162-m)*g)/EPS
            if Y<4*l*l*j:return 100
            u,b=table(i,ceil(Y*8))
            if u>X:return 100
            if u<=j and b<=g:break
            j,g=max(j,u),max(g,b)
        pp=min(9*t,p)
        B=A-(162-3*m)*g+Q('.016')*Y+36*t*pp-2*pp*pp-9*l*l*j
        if B<0:return 100
        if sign==1:
            k=18*D+h*h/4
        else:
            k=18*t-v-3*j
        val=max(k*l,k*h)
        return ALO*g-val-root((X-j+(p-l*l)/2)*B)
    def rec(args,depth):
        nonlocal best,deep
        val=gap(*args)
        deep=max(deep,depth)
        if val>0:
            best=min(best,val)
            return
        if depth>=30:
            raise ValueError([float(x) for x in args]+[float(val)])
        i=0 if 2*(args[1]-args[0])>args[3]-args[2] else 2
        a=args[:];b=args[:]
        a[i+1]=b[i]=(args[i]+args[i+1])/2
        rec(a,depth+1);rec(b,depth+1)
    for sign in [-1,1]:
        w=24*(t+D)
        rec([F(0),root(w),F(0),w,sign],0)
    print('t,D,nodes,depth,gap x10^6',t,D,n,deep,best*10**6//1,flush=True)
if __name__=='__main__':
    certify(Q('.225'), Q('.001'))
    certify(Q('.23'), Q('.002'))
    certify(Q('.232'), Q('.001'))
    certify(Q('.234'), Q('.0003'))
