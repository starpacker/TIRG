"""Floating screen of the signed inhomogeneous correction, reevaluated by exact upper tangents."""
from pathlib import Path
import numpy as np
import json
from math import exp,cosh,sinh
here=Path(__file__).resolve().parent
raw=here.parents[1]/'goal03r4_next/a_lower/cone/force.tsv'
grid=np.arange(20,56)
p=np.array([int(x.split()[1])/1.e60 for x in raw.read_text().splitlines()[1:36]])
def fee(c):
    return np.sqrt(np.maximum(0,np.diff(np.maximum(0.,np.sqrt(grid/100)-np.sqrt(c))**2)@p)/(64*np.pi))
fees=np.array([fee(k/100)for k in grid])
E=np.array([.697628544,3.141107333])
X=1/(1-np.exp(-1.37))
C=.5*cosh(.30)*X
K=(exp(.3)-exp(-1.37))*X
Q=np.array([[[cosh(k/3200),sinh(k/3200)],[sinh(k/3200),cosh(k/3200)]]for k in grid])
def cost(r,cap,alpha=np.sqrt(8.548457),beta=22.5,change=False):
    M=Q[cap-20]
    t=1.e3*K*fees[cap-20]
    y=np.zeros((49,2))
    new=cap.copy()
    for j in range(48):
        y[j+1]=(r[j]+np.sqrt(M[j]@y[j]))**2
    b=np.sqrt(y[48])
    c=cap[48:].sum()/3200
    d=np.array([cosh(c)-1,sinh(c)])
    q=np.sqrt(d@y[48])
    gross=C*((b[0]+alpha)**2+(beta+q)**2)
    tail=t[48:]@np.exp(np.r_[0,np.cumsum(cap[48:63])]/6400)
    z=np.sqrt(y[48].sum())
    tv=tail*z+t[1:48]@np.sqrt(y[1:48].sum(1))
    dy=C*(np.array([1+alpha/b[0],0.])+(1+beta/q)*d)+tail/(2*z)
    if change:
        cc=grid/200
        zz=np.sqrt((np.cosh(cc)-1)*y[48,0]+np.sinh(cc)*y[48,1])
        xx=np.arange(16)[None,:]*grid[:,None]/6400
        post=C*(beta+zz)**2+K*1.e3*fees*z*np.exp(xx).sum(1)
        new[48:]=grid[np.argmin(post)]
    g=np.empty_like(r)
    for j in range(47,-1,-1):
        h=dy*np.sqrt(y[j+1])
        g[j]=h/r[j]
        if j:
            if change:
                v=((np.sqrt(Q@y[j])+r[j])**2)@dy + K*1000*fees*np.sqrt(y[j].sum())
                new[j]=grid[np.argmin(v)]
            dy=M[j].T@(h/np.sqrt(M[j]@y[j]))+t[j]/(2*np.sqrt(y[j].sum()))
    if change:return new,y,q
    return gross,tv,g
def charge(cap,beta=22.5,err=2e-7):
    # Primal maximization over nonnegative norm budgets; g is the gradient w.r.t. r**2.
    r=np.broadcast_to(np.sqrt(E/48),(48,2))
    for i in range(120):
        base,tv,g=cost(r,cap,beta=beta)
        gap=E@g.max(axis=0)-(g*r*r).sum()
        if gap<err:break
        r=g*r
        r*=np.sqrt(E/(r*r).sum(axis=0))
    return base+tv+gap,r,base,tv,gap
def header():
    print('cap prices in units 1e-6, beta=.0225, before inherited TV')
    print('earlier',C*(288.270472+3.584239756*8.548457+1.199707190*22.5**2)+K*8.609443)
def scan():
    header()
    print('single TV prices', list(zip(grid[::3].tolist(),(1e6*fees[::3]).round(4).tolist())))
    for i in [55,46,42,39,36,33,30,27,24]:
        cap=np.r_[np.full(48,i),np.full(16,27)]
        x,r,v,t,g=charge(cap)
        print(i,x,v,t,g,flush=True)
def optimize(beta=22.):
    cap=np.r_[55,np.full(47,32),np.full(16,27)]
    best=None
    for i in range(8):
        s,r,a,v,gap=charge(cap,beta,err=2e-5)
        if best is None or s<best[0]:best=s,r,cap,a,v
        new,y,q=cost(r,cap,beta=beta,change=True)
        if np.all(cap==new):break
        cap=new
    s,r,cap,a,v=best
    print('design',beta,s,a,v,cap.tolist(),flush=True)
    return cap
if __name__=='__main__':optimize()
