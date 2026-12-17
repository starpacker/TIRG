"""Design only: mixed projected positive call and negative guaranteed put."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
from pathlib import Path
from math import *
import sys,json,numpy as np
from scipy.special import ndtr
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'clock'))
from calendar_bound import grid
ref=json.loads((base/'label'/'report.json').read_text())
def options():
    g=np.array([(float(s),float(t)) for s,_,t,_,_ in grid])
    return g[np.arange(0,len(g),6)]
def call(x,k,v):
    y=np.log(k/x)
    t=np.sqrt(2*v)
    return x*ndtr((v-y)/t)-k*ndtr((-v-y)/t)
def BS(side,x,k,v,h):
    # uniform strikes; upper via chord
    a=np.linspace(-1,1,9)
    res=0
    for j,u in enumerate(a):
        w=k*(1+h*u)
        res+=(call(w,x,v) if side<0 else call(x,w,v))*(.5 if j in (0,8) else 1)
    return res/8
def puts(s,z):
    g=options()
    v=g[:,0,None,None]
    h=np.arange(1,11)[None,:,None]/50
    y=BS(-1,exp(s),z,v,h)
    r=y+z*(1+h)**2/(2*h)*g[:,1,None,None]
    loc=np.column_stack(np.unravel_index(r.reshape(-1,len(z)).argmin(0),r.shape[:2]))
    return r.min((0,1)),g[loc[:,0],0],(loc[:,1]+1)/50
def calls(z,N=.025):
    a=options()
    a=a[(a[:,0]>=.2)&(a[:,0]<=.9)]
    h=np.arange(2,15,2)/50
    # reference Gaussianized center, not a bound
    theta=.019
    grid=z[None,None,:]
    t=a[:,0,None,None]/4
    h=h[None,:,None]
    model=BS(1,1,grid,t+theta,h)
    growth=grid*(1+h)**2/(2*h)*a[:,1,None,None]/4
    residual=.52*N**2/grid
    v=model+growth+residual
    loc=np.column_stack(np.unravel_index(v.reshape(-1,len(z)).argmin(0),v.shape[:2]))
    return v.min((0,1)),a[loc[:,0],0],h.ravel()[loc[:,1]]
def plan(N=.025):
    z=np.exp(np.arange(55,281)/50)
    p,t,h=calls(z,N)
    grid={v['i']:v['H'] for v in ref['grid']}
    for i in range(350,901,25):
        s=i/100
        q,u,r=puts(s,z)
        j=np.argmin(p+q)
        print(i,*(round(x,4) for x in [z[j],t[j],h[j],u[j],r[j]]),*(round(x*1e6,2) for x in [p[j],q[j],p[j]+q[j],grid.get(i,0.)]),flush=True)
if __name__=='__main__':plan()
