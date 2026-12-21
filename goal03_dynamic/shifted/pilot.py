"""Exploratory conic separation only, no certificate until verified on quadrants."""
import numpy as np
from scipy.optimize import linprog
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
get=lambda name:json.loads((here.parent/(name+'.json')).read_bytes())
def search(K,p,M=None,D=None):
    if M is None:M=np.array([30.,65,160,550,3900])[:p+1]
    if D is None:D=np.array(get('strong_score/force')['rms'][str(K)][:p+1],float)**2
    q=K+2.974
    d=.115
    rho=np.r_[np.linspace(.01,5.,80),6.,7.,9.,12.,20.,45.,1000.]
    u,k,t=(i.ravel() for i in np.meshgrid(rho,[9,81],np.linspace(-1,1,51)))
    y=u*t;v=u**2*(1-t*t)/d;z=y+.824
    L=1+122*d-y*z-y*z**3/6+(-d-z*(y+d*z)/2)*v+(-d+.02*y)*k*v-d*v*v/6
    L+=v*(y+3*d*z-.06*d*k)**2/(24*d)
    U=u**2
    h=y*y+d*d*v
    # retain maximum generator at each U for each degree via weighted comparison
    n=p+1
    B=np.array([U**j for j in range(n)]).T
    X=np.array([j*U**(j-1) for j in range(n)]).T
    Y=np.array([j*(j-1)*U**(j-2) for j in range(n)]).T
    T=B-(L[:,None]*X+2*h[:,None]*Y)/q
    G=X*(2*np.sqrt(h)/q)[:,None]
    r=U**p
    # variables z=2q w, pay A,B. Z=T z - r. Z >= (Bz-r)^2/A + (Gz)^2/B2.
    # choose initial 8 directions
    cost=np.r_[M/q,D,M]
    use=np.arange(len(U))[::37]
    def plane(j,s,t):
        denom=(1+U[j])**(p+1)
        return np.c_[(2*s[:,None]*B[j]+2*t[:,None]*G[j]-T[j])/denom[:,None],
                     -B[j]*(s*s/denom)[:,None],-B[j]*(t*t/denom)[:,None],(2*s-1)*r[j]/denom]
    cuts=np.vstack([plane(use,np.full(len(use),s),np.full(len(use),t)) for s,t in [(0,0),(-1,0),(.5,0),(1,0),(0,1),(0,2)]])
    for it in range(40):
        sc=np.maximum(np.max(abs(cuts[:,:-1]),0),cost/1e6)
        lp=linprog(cost/sc,A_ub=cuts[:,:-1]/sc,b_ub=cuts[:,-1]-1e-9,options={'primal_feasibility_tolerance':1e-10})
        if not lp.success:raise RuntimeError(lp.message)
        x=lp.x/sc
        dz,da,db=np.split(x,3)
        A=B@da;B2=B@db
        s=np.clip((B@dz-r)/np.maximum(A,1e-24),-1e3,1e3)
        t=np.clip((G@dz)/np.maximum(B2,1e-24),-1e3,1e3)
        mat=plane(np.arange(len(r)),s,t)
        gap=mat[:,:-1]@x-mat[:,-1]
        if gap.max()<0:break
        pts=gap.reshape(-1,len(rho),51).max(axis=2).argmax(axis=0)
        idx=np.arange(len(rho))*51+pts*len(rho)*51
        idx+=gap.reshape(-1,51)[idx//51].argmax(axis=1)
        cuts=np.vstack([cuts,mat[idx[gap[idx]>0]]])
    return dict(estimate=cost@x+D[-1],gap=gap.max(),iterations=it,coefficients=x.tolist())
if __name__=='__main__':
    for k in (9,18,45):
        for p in (3,4):
            print(k,p,search(k,p),flush=True)
