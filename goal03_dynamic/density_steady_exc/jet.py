"""White derivatives of the two camera drifts. Static points in physical centred units."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
import sys
from itertools import product
from collections import defaultdict
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mh_gate'))
import space
w=list(map(tuple,np.r_[space.k,-space.k[1:]].astype(int)))
idx={v:i for i,v in enumerate(w)}
K=[int(9*sum(k*k for k in i))for i in w]
q=[F('2.974')+k for k in K]
def sub(i,j):return tuple(x-y for x,y in zip(i,j))
def add(i,j):return tuple(x+y for x,y in zip(i,j))
@cache
def coeff(t,i,j,s):
    a=F(K[i]+K[j]-K[t],100)-F('.412')
    if s:
        a-=((K[i]-K[t])*q[i]+(K[j]-K[t])*q[j])/(25*(q[t]+q[i]+q[j]))
    return a
def root(x):
    y=float(x)**.5
    assert abs(F(y)**2-x)<=x/F(10**14)
    return y
def value(x):
    y=float(x)
    assert abs(F(y)-x)<=abs(x)/F(10**15)
    return y
@cache
def table(arm=0):
    cam,hid=(list(map(int,v))for v in list(space.angles())[arm])
    assert len(cam)==6
    pv=[int(i in cam)for i in range(123)]
    bins={}
    mass=defaultdict(F)
    pairs=[]
    for i in range(123):
        for j in range(i,123):
            p=add(w[i],w[j])
            if not any(sub(w[t],p)in idx for t in cam):continue
            d=pv[i]*pv[j]
            mass[p,d]+=(1+(i!=j))/(q[i]*q[j])
            if p not in bins:bins[p]=len(bins)
            if any(sub(w[t],p)in idx for t in cam[:3]):pairs.append([i,j,bins[p],d])
    groups=[(p,0)for p in bins]+[h for h in mass if h[1]]
    assert len(groups)<1100 and len(pairs)<8000
    cn=np.zeros((8000,4),dtype='<i4');cn[:len(pairs)]=pairs
    bn=np.zeros((1100,6),dtype='<i4');weights=np.zeros(1100)
    for b,(p,d)in enumerate(groups):
        weights[b]=-root(mass[p,d])/2
        for a,t in enumerate(cam):
            i=idx.get(sub(w[t],p),123)
            bn[b,a]=i if i==123 or not (d and pv[i]) else 123
    u=np.zeros((2,6));v=np.zeros_like(u);g=np.zeros((2,3,123))
    dx=np.zeros((3,123),dtype='<i4')
    raw=np.zeros_like(dx)
    for a,t in enumerate(cam):
        for s in range(2):
            r=r2=F()
            for i in range(123):
                p=sub(w[t],w[i])
                j=idx.get(p,123)
                if a<3:dx[a,i]=bins[p];raw[a,i]=j
                if j==123 or (pv[i] and pv[j]):continue
                z=coeff(t,i,j,s)
                if a<3:g[s,a,i]=value(2*z)
                r+=z/(q[i]*q[j])
                r2+=z*z/(q[i]*q[j])
            m=mass[w[t],0]
            u[s,a]=value(r)/root(m)
            v[s,a]=value(r2-r*r/m)
    white=[root(1/x)for x in q]
    lin=[value(F(t)+sum(1/(2*q[i])for i in hid))for t in ('.425','.575')]
    pos=[bins[w[t]]for t in cam]
    integers=np.concatenate([np.asarray(j,dtype='<i4').ravel() for j in ([len(pairs),len(groups),0,arm],cam,pv,cn,bn,pos,dx,raw,[0])])
    assert len(integers)%2==0
    doubles=np.concatenate([np.asarray(j,dtype='<f8').ravel()for j in (weights,np.zeros(6),u,v,lin,white,g)])
    return integers.tobytes()+doubles.tobytes()
class Engine:
    def __init__(self,arms=(0,)):
        self.d,self.clean=space.gcc(here/'jet.c')
        ct=space.ct
        self.d.jetblock.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
        self.d.jetblock.restype=None
        self.tables={a:table(a)for a in arms}
        for t in self.tables.values():assert self.d.jetsize()==len(t)
    def run(self,z,arm=0):
        z=np.ascontiguousarray(z,dtype='d')
        out=np.empty((len(z),4))
        assert z.shape==(len(z),123)
        self.d.jetblock(self.tables[arm],len(z),z.ctypes.data,out.ctypes.data)
        return out
