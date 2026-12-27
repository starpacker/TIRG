"""Truncated bivariate polynomial evaluation of frozen prospective bounded closure witness.
Exact coefficients at g=H=0, not a physical response estimate.
"""
import numpy as np,json
from pathlib import Path
from camera_bounded_closure_witness import SIGMA,witness
K=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
def mul(a,b):
    out={}
    for i,p in a.items():
        for j,q in b.items():
            k=(i[0]+j[0],i[1]+j[1])
            if sum(k)>2:continue
            out[k]=out.get(k,0)+p*q
    return out
def conj(a):return {k:v.conj()for k,v in a.items()}
def psi(x):
    a={k:z/SIGMA for k,z in x.items()};t=mul(a,conj(a));t={k:v.real for k,v in t.items()};t[0,0]+=1
    norm=t[0,0];b={k:v/norm for k,v in t.items()if k!=(0,0)}
    s={(0,0):1.};t2=mul(b,b)
    for k,v in b.items():s[k]=s.get(k,0)-.5*v
    for k,v in t2.items():s[k]=s.get(k,0)+.375*v
    return {k:v/np.sqrt(norm)for k,v in mul(a,s).items()}
def select(x,j,k):return {p:z[...,j,k]for p,z in x.items()}
def core(x,c):
    if c=='A':
        a=mul(mul(select(x,0,0),select(x,1,1)),mul(select(x,3,1),select(x,4,2)))
    elif c=='B':
        a=mul(mul(conj(select(x,0,0)),select(x,2,1)),select(x,4,2))
    else:raise ValueError(c)
    return {k:v.real for k,v in a.items()}
def coefficients(X,V,W,c):
    P=psi(dict(zip(K,[X,V[0],V[1],W[0],W[1],W[2]])))
    A=core(P,c);B=core({k:v[...,::-1,:]for k,v in P.items()},c);return np.stack([(A[k]-B[k])/2 for k in K])
def audit():
    rng=np.random.default_rng(202612270898);shape=(12,5,3)
    def r(s):return rng.normal(size=s)+1j*rng.normal(size=s)
    X=r(shape);V=.2*r((2,*shape));W=.1*r((3,*shape));eps=1e-4;rows=[]
    def f(g,H,c):return witness(X+g*V[0]+H*V[1]+g*g*W[0]+g*H*W[1]+H*H*W[2],c)
    for c in ['A','B']:
        p=coefficients(X,V,W,c)
        z=f(0,0,c);g=(f(eps,0,c)-f(-eps,0,c))/(2*eps);H=(f(0,eps,c)-f(0,-eps,c))/(2*eps)
        G=(f(eps,0,c)+f(-eps,0,c)-2*z)/(2*eps**2)
        J=(f(eps,eps,c)-f(eps,-eps,c)-f(-eps,eps,c)+f(-eps,-eps,c))/(4*eps**2)
        V2=(f(0,eps,c)+f(0,-eps,c)-2*z)/(2*eps**2)
        err=np.max(abs(p-np.stack([z,g,H,G,J,V2])),axis=1);assert max(err)<1e-5
        rows.append(dict(camera=c,errors_by_coeff=err.tolist()))
    o=dict(scope='artificial bivariate polynomial witness derivative finite differences, no physical movie or response',seed=202612270898,rows=rows)
    (Path(__file__).resolve().parent/'bounded_closure_witness_tangent_audit.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
if __name__=='__main__':audit()
