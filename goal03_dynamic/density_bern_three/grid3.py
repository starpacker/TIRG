"""Cell-wise Bernstein envelopes for the marked lag of a single latest mode."""
from pathlib import Path
import sys
root3=Path(__file__).resolve().parent
sys.path.insert(0,str(root3.parent/'density_force_p'))
from apply_p import *
from math import factorial,comb
from functools import cache
from collections import defaultdict
from itertools import product
def linear(C,a,b):
    # Bernstein degree n times an affine factor with endpoint values a,b.
    # C=(positions,n+1,columns). For node-by-node Lagrange factors a,b can have distinct columns.
    n=C.shape[1]
    i=np.arange(n)[None,:,None]/n
    v=np.zeros((len(C),n+1,C.shape[2]))
    v[:,:-1]=(1-i)*C*a[:,None,:]
    v[:,1:]+=((1/n)+i)*C*b[:,None,:]
    return v
def elevate(C):
    return linear(C,np.ones((len(C),1)),np.ones((len(C),1)))
def lagrange(nodes,a,b):
    d=len(nodes)
    P=np.ones((len(a),1,d))
    for offset in range(1,d):
        g=np.roll(nodes,offset)
        P=linear(P,(a[:,None]-g)/(nodes-g),(b[:,None]-g)/(nodes-g))
    return P
def lag_integral(N,start,end,beta):
    V,W=N.N.u,N.N.w
    A=np.repeat(start,len(V))[:,None]
    B=np.repeat(end,len(V))[:,None]
    Z=np.tile(V,len(start))[:,None]
    P=lagrange(N.x,(A*Z).ravel(),(B*Z).ravel())
    coeff=(-beta*(1-Z))[:,None,:]
    val=P
    for r in reversed(range(1,19)):
        P=elevate(P)
        val=P+linear(val,A,B)*(coeff/r)
    result=linear(val,A,B).reshape(len(start),len(V),37,18)
    return np.einsum('j,ijkt->ikt',W,result)
def lag_motion(N,start,end):
    P=lagrange(N.x,start,end)
    for _ in range(19):P=elevate(P)
    return P
def render(E,cells,N):
    # The slot geometry is already signed. The only Taylor expansion occurs for y>=b.
    q0=sum(f.q(i)for i in E)
    beta=f.h*q0
    large=defaultdict(lambda:np.zeros((cells,37,18)))
    small=defaultdict(float)
    edge=defaultdict(lambda:np.zeros((cells,37,18)))
    v=np.arange(cells)/cells
    @cache
    def main(m):return lag_integral(N,m-v,m-v-1./cells,beta)
    @cache
    def shift0(m):return lag_motion(N,m-v,m-v-1./cells)
    for early,T,b,w in schedules(E):
        def label(j,ell,k):
            i,t=early[j]
            rest=tuple((a,max(0,r-ell))for a,r in early[:j]+early[j+1:])
            return f.shape_name(i,rest,k).replace('/','-')
        amp=w*1e6*np.exp(-f.h*sum(f.q(i)*(b-t)for i,t in early))
        for k in range(T-b):
            zmu=T-b-k
            poly=main(zmu)
            for j in range(3):
                tag=label(j,b,k)
                large[tag]+=amp*poly
                small[tag]+=abs(amp)*zmu*18*(beta*zmu)**19/factorial(19)
        for ell in range(b):
            rho=f.h*sum(f.q(i)for i,t in early if t<=ell)
            val=f.h*sum(f.q(i)*(ell-t)for i,t in early if t<=ell)
            amp=w*1e6*np.exp(-val)*(-np.expm1(-rho))/rho
            for k in range(b-ell,T-ell):
                poly=shift0(T-ell-k)
                for j,(i,t)in enumerate(early):
                    if t<=ell:edge[label(j,ell,k)]+=amp*poly
    return {t:large[t]+edge[t]for t in sorted(set(large)|set(edge))},dict(small)
def nodes(E,cells):
    N=Time(18)
    ref=N.assignment(E)
    raw,tail=render(E,cells,N)
    assert set(raw)==set(ref)
    u=f.Nodes(10).u*cells
    j=u.astype(int);s=u-j
    P=np.stack([comb(36,k)*s**k*(1-s)**(36-k)for k in range(37)],axis=1)
    err={t:float(np.max(np.abs(np.einsum('ui,uij->uj',P,C[j])-ref[t])))for t,C in raw.items()}
    print(code(E),'max',max(err.values()),'tail',max(tail.values()),flush=True)
    assert max(err.values())<1.e-6
    return raw,tail,err
if __name__=='__main__':
    for cells in (1,2,4,8):
        for E in selected():nodes(E,cells)
