"""Simultaneous bound, integer spectral integration and rational interval subdivision."""
from window import *
from functools import lru_cache
from signed import ceil,lattice
def grouped(R):
    n,build=lattice(R)
    def compact(gu):
        raw,vol,d,r=build(gu)
        groups={}
        for h,z,num,p in raw:
            k=p*1024//d
            i,j,w,u=groups.get(k,(0,0,0,p))
            groups[k]=(max(i,h),max(j,z),w+num,min(u,p))
        return list(groups.values()),vol,d,r
    return n,compact
def full(t,D,limit=30,R=None):
    nmax,build=(N,grid) if R is None else grouped(R)
    cells=build((nmax+t*t/(4*(F(1,18)-TA/16)))/8)
    @lru_cache(None)
    def table(i,k):
        return floor_pair(cells,F(i,500),F(k,8))
    n=0;best=100;deep=0
    def check(x,y,l,h,v,w,sign):
        nonlocal n
        n+=1
        H=18*(D+t)-3*x
        if H<v+3*l*l/4:return 100
        h=min(h,root(4*(H-v)/3))
        w=min(w,H-3*l*l/4)
        y=min(y,6*(D+t)-v/3-l*l/4)
        p=min(h*h+w,H+h*h/4)
        z=min(9*t,p+y,18*(D+t)-2*x+h*h/4)
        cap=D+h*h/8+w/9
        i=ceil(cap*500)
        m=AHI*h if sign==1 else -ALO*l
        a=18*nmax+18*t*z-z*z
        j=g=0
        for _ in range(6):
            Y=(a-(162-m)*g)/EPS
            if Y<4*l*l*j:return 100
            u,b=table(i,ceil(Y*8))
            if u>y:return 100
            if u<=j and b<=g:break
            j,g=max(j,u),max(g,b)
        pp=min(9*t,p)
        B=a-(162-3*m)*g+Q('.016')*Y+36*t*pp-2*pp*pp-9*l*l*j+F(36,(R or 100000)**3)
        if B<0:return 100
        d=y-j
        T=H-3*l*l/4
        zeta=min(w,max(v,2*T/3))
        val=zeta*root(T-zeta)
        if sign==1:
            val+=h*(18*D+h*h/4+w/2)
            k=3*l
        else:
            b=18*t-l*l-3*j-3*v/2
            val+=max(h*b,l*b)
            k=0
        u=min(d,B/(4*k*k)) if k else d
        return ALO*g-val-root(u*B)+k*u
    def rec(args,depth):
        nonlocal best,deep
        gap=check(*args)
        deep=max(deep,depth)
        if gap>0:
            best=min(best,gap)
            return
        if depth>=limit:
            raise ValueError([float(x) for x in args]+[float(gap)])
        i=max([0,2,4],key=lambda i: (args[i+1]-args[i])*[5,0,2,0,1][i])
        a=args[:];b=args[:]
        a[i+1]=b[i]=(args[i]+args[i+1])/2
        rec(a,depth+1);rec(b,depth+1)
    for sign in [-1,1]:
        rec([F(0),6*(t+D),F(0),root(24*(t+D)),F(0),18*(t+D),sign],0)
    print(R or '>=100000','all S',t,D,n,deep,best*10**6//1,flush=True)
if __name__=='__main__':
    for r in (3,4,6,12,24,48,96):
        full(Q('.25'),Q('.012'),R=r)
    full(Q('.25'),Q('.018'))
    full(Q('.28'),Q('.001'))
