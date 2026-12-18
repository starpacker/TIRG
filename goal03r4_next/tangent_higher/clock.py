"""Static-bound optional clock screening. Diagnostic only."""
import os,sys
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent_source'))
import power as p
import numpy as np
from scipy.linalg import expm
from scipy.special import ndtr,ndtri
from math import comb
import functools
def gen(n):
    idx=np.arange(n//2+1)
    A=np.diag(idx*2*(n-2*idx)).astype(float)
    for j in range(n//2):
        A[j,j+1]=comb(n-2*j,2)
        A[j+1,j]=comb(2*j+2,2)
    return A
@functools.lru_cache(None)
def table():
    x=np.array([0]+list(np.cumsum([float(r)*32 for r,c in p.grid()])))
    pr=np.array([float(c) for r,c in p.grid()])
    S=np.r_[np.cumsum((np.diff(x)*pr)[::-1])[::-1],0.]
    return x,pr,S
def tail(t):
    x,pr,S=table()
    low=t[:,None]-x
    ans=np.min(S/np.maximum(low,1.e-90)+(low<=0)*1.e90,axis=1)
    return np.minimum(1.,ans)
def moments(t,z,n):
    A=gen(n)
    d,U=np.linalg.eig(A)
    return (np.exp(np.outer(t,d))*(np.linalg.solve(U,z[n]))[None,:])@U.T
def run(z,j,t,n):
    p=tail(t)
    age=t*j/32
    x=moments(age,z,n)
    r=x
    levels=sorted(z.keys())
    for k in levels:
        if k<=n:continue
        y=moments(age,z,k)
        h=np.arange(n//2+1)*k/n
        g=h-h.astype(int)
        q=y[:,h.astype(int)]**(1-g)*y[:,np.ceil(h).astype(int)]**g
        r=np.minimum(r,q**(n/k)*p[:,None]**(1-n/k))
    dt=(t[1]-t[0])*j/32
    return z[n]+gen(n)@(dt*r.sum(0))
def show():
    z0,*_=p.data();z={n:np.array(list(map(float,x))) for n,x in z0.items()}
    t=(np.arange(1100)+.5)*.0005
    for j in (1,4,8,12,15):
        for n in [4,6,8,10]:
            m=run(z,j,t,n)
            print(j,n,m)
if __name__=='__main__':show()
