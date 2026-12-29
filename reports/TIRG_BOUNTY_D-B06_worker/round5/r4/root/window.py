"""Finite-box weighted secant; only rational arithmetic. Uses common score integration."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'moments'))
from signed import F,Q,grid,N,TA,ALO,AHI,EPS,root,floor_pair

def cert(t,D,B,width=Q('.01'),require=True):
    data=grid((N+t*t/(4*(F(1,18)-TA/16)))/8)
    def check(lo,hi,sign):
        z=6*(D+t)+3*hi*hi/4+2*B/3
        xd=6*(D+t)-lo*lo/4+2*B/3
        cap=D+hi*hi/8+B/9
        w=AHI*hi if sign==1 else -ALO*lo
        j=g=0
        for _ in range(6):
            u=min(max(9*t,j+lo*lo),z)
            Y=(18*N+18*t*u-u*u-(162-w)*g)/EPS
            b=Y-4*lo*lo*j
            if b<0 or xd<j:return F(100)
            j1,g1=floor_pair(data,cap,Y)
            j,g=max(j1,j),max(g1,g)
        d=xd-j
        b=Y-4*lo*lo*j
        if d<0 or b<0:return F(100)
        if sign==1:
            val=hi*(18*D+hi*hi/4+2*B)
            k=2*lo
        else:
            val=hi*max(0,18*t-lo*lo-3*j)
            k=lo
        x=min(d,b/(4*k*k)) if k else d
        return ALO*g-val-root(x*b)+k*x
    best=100
    total=0
    def recurse(a,b,sign):
        nonlocal best,total
        gap=check(a,b,sign)
        total+=1
        if gap<Q('.003') and b-a>width:
            recurse(a,(a+b)/2,sign);recurse((a+b)/2,b,sign)
        else:
            best=min(best,gap)
    for sign in [-1,1]:
        recurse(F(0),root(24*(D+t)),sign)
    print(t,D,B,'nodes',total,'gap floor x1e6',best*10**6//1,flush=True)
    if require: assert best>0
    return best
if __name__=='__main__':
    for a,b,c,w in [('.25','.025','.010','.004'),('.28','.015','.010','.004'),('.29','.008','.010','.004'),('.30','.002','.003','.002')]:
        cert(Q(a),Q(b),Q(c),Q(w),True)

