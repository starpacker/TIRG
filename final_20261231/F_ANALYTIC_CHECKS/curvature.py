"""Deterministic polynomial generator check of hidden dissipation from even covariance.
No stationary trajectories or new physical acquisition."""
import numpy as np,json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'E_M2_FINITE_LAG_GALERKIN'))
from lag_replay import moments
Hlin=1.5*np.eye(4)
Hlin[0,2]=Hlin[2,0]=Hlin[1,3]=Hlin[3,1]=-.5
K=np.zeros((4,4));K[0,1]=-1;K[1,0]=1;K[2,3]=-1;K[3,2]=1
def sh(a,i,n):
    v=list(a);v[i]+=n;return tuple(v)
def L(p,g):
    B=-np.eye(4)+g*K
    lin=B@Hlin
    out={}
    def add(a,v):out[a]=out.get(a,0.)+v
    for a,c in p.items():
        for i in range(4):
            if a[i]>=2: add(sh(a,i,-2),c*a[i]*(a[i]-1))
            if not a[i]: continue
            b=sh(a,i,-1)
            for j in range(4):
                if lin[i,j]:add(sh(b,j,1),c*a[i]*lin[i,j])
                if B[i,j]:
                    for ell in range(j//2*2,j//2*2+2):
                        add(sh(sh(b,j,1),ell,2),c*a[i]*B[i,j])
    return out
def ip(p,q,m):
    return sum(c*d*m[tuple(x+y for x,y in zip(a,b))] for a,c in p.items() for b,d in q.items())
def run(dx):
    m=moments(dx,12)
    coords=[{sh((0,0,0,0),i,1):1.} for i in range(4)]
    res=[]
    for g in [0.,.1,.2,.3,-.2]:
        curv=[ip(f,L(L(f,g),g),m) for f in coords]
        Sf2=[ip(L(f,0),L(f,0),m) for f in coords]
        Afs=[{k:0 for k in []} for _ in coords]
        for i,f in enumerate(coords):
            ag=L(f,g); ss=L(f,0)
            keys=ag.keys()|ss.keys();Afs[i]={k:ag.get(k,0.)-ss.get(k,0.) for k in keys}
        actual=sum(ip(a,a,m) for a in Afs)
        # Only even coords 0, 2 viewed. A has J repeated and unknown magnitude.
        recovered=2*sum(Sf2[i]-curv[i] for i in [0,2])
        assert abs(actual-recovered)<1e-10
        res.append(dict(g=g,known_reversible_curvatures=[Sf2[i] for i in [0,2]],observed_even_curvatures=[curv[i] for i in [0,2]],hidden_epr_direct=actual,hidden_epr_from_even_curvature=recovered,error=abs(actual-recovered)))
    return res
if __name__=='__main__':
    print(json.dumps(dict(scope='two-site illustrative M2; deterministic Gibbs polynomial generator algebra',coarse=run(.1),fine=run(.05)),indent=2))
