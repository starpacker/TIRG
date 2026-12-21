"""Unitary dilation and a common frequency majorant for real-semigroup histories."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from math import factorial,sqrt
import numpy as np
import scipy.special as sp
import json,tempfile,sys
here=Path(__file__).resolve().parent
adj=here.parent/'density_reflect_high'
steps=10
x,w=np.polynomial.legendre.leggauss(steps)
tau=np.arange(3).repeat(steps)+np.tile((1+x)*.5,3)
weights=np.tile(w*.5,3)
branch=[(6,3),(7,3),(8,3),(9,3),(8,2),(6,2),(7,2),(6,0)]
hooks=[(4,0),(3,0),(3,1),(2,1),(2,2),(1,2),(1,3),(0,0)]
def root(M):
    d,U=np.linalg.eigh((M+M.swapaxes(-1,-2))*.5)
    return U*np.sqrt(np.maximum(d,0))[...,None,:]
def expansion(s):
    k=(1 if s=='a'else 2)
    b=40.497-(1-.68261479)*(2.974+9*k)
    return np.exp(.004*tau*b)
def start(work,s,tag=None):
    if tag is None:tag=s
    data=np.load(work/(tag+'_angular.npz'))
    A,tags,L,phi=[data[g]for g in ['A','tags','L','phi']]
    op=np.asarray(json.loads((adj/'scale.json').read_bytes())['op'])
    hi=phi.max(axis=0)
    for u,(a,b)in enumerate(hooks[:-1]):
        for m in range(6,10):
            op[m-a+b,m]-=sqrt(factorial(m)*factorial(m-a+b))/factorial(m-a)*sqrt(hi[u])
    assert op[:,6:].min()>-1e-10
    result=[]
    for j,(m,r)in enumerate(branch):
        T=L[tags[:,0]==m]
        for k,Y in enumerate(A[j]):
            if not np.any(Y):continue
            kin=np.arange(max(1,k),min(9*m,k+9*r)+1)
            kin=kin[kin%2==(1 if s=='a'else 0)]
            if not len(kin):continue
            V=root(Y.transpose(2,0,1))
            scale=np.array([sqrt(factorial(m)*factorial(m-a+b))/factorial(m-a) if a else 1. for a,b in hooks])
            V*=scale[:,None,None]
            result.append((j,k,T[kin-1],V))
    return result,np.maximum(op,0)
def pre(rows,op):
    # Candidate temporal Gram. Only used for selecting W.
    P=np.zeros((len(branch),len(hooks),30,30))
    for j,k,T,V in rows:
        mid=T[len(T)//2]@V
        P[j]+=mid@mid.transpose(0,2,1)
    return P
def bill(M,op):
    # shape: branches x hooks, input norms
    rows=np.zeros((12,len(branch)))
    for j,(m,r)in enumerate(branch):
        for l,(a,b)in enumerate(hooks[:-1]):
            rows[m-a+b,j]+=M[j,l]
        rows[:,j]+=M[j,-1]*op[:,m]
    return rows
def transform(omega,t=10):
    # Test the piecewise Legendre interpolant of the discounted temporal input.
    D=np.arange(t)
    leg=np.polynomial.legendre.legvander(x,t-1).T*(w*.5)[None,:]*(1+2*D[:,None])
    seg=(sp.spherical_jn(D[None,:],omega[:,None]*.5)*(1j**D)[None,:])@leg
    return np.hstack([np.exp(1j*omega[:,None]*(k+.5))*seg for k in range(3)])
def optimize(P,op,E,rounds=3):
    # F^* F = M. Monochrome dual of minimum trace PSD bowl.
    P=P.copy()
    c=np.sqrt(np.maximum(0,np.diagonal(P,axis1=-1,axis2=-2)))@weights
    cash=np.array([bill(row.reshape(c.shape),op).sum(axis=1) for row in np.eye(c.size)])
    for _ in range(rounds):
        n=bill(c,op).sum(axis=1)
        g=(cash@n).reshape(c.shape)
        M=np.einsum('ijst,ij->st',P,g/np.maximum(1.e-30,c))
        d,U=np.linalg.eigh((M+M.T)*.5)
        p=np.sqrt(np.maximum(d,d[-1]*1.e-13))
        T=E@U*p
        prob=np.ones(len(T))/len(T)
        best=np.inf
        for it in range(65):
            G=(T.conj().T@(T*prob[:,None])).real
            l,Q=np.linalg.eigh((G+G.T)*.5)
            z=np.sqrt(np.maximum(l,l[-1]*1.e-14))
            diff=(abs(T@Q)**2)@(1/z)
            val=z.sum()*diff.max()
            if val<best:
                best=val
                A=(U/p)@(Q*np.sqrt(z*diff.max()))
                B=A@A.T
            prob*=(diff/diff.max())**1.95
            prob+=1.e-18
            prob/=prob.sum()
        c=np.sqrt(np.maximum(0,np.einsum('ijfh,fh->ij',P,B)))
    return B
def bound(rows,op,B):
    R=root(B).T
    y=np.zeros((len(branch),8))
    for j,k,T,V in rows:
        # Kinetic uncertainty over all legal frequency tags. Form an iterated
        # two-matrix trace majorant, starting at the central kinetic.
        Y=(R@T)[None,:,:,:]@V[:,None,:,:]
        M=Y.swapaxes(-1,-2)@Y
        C=M[:,0].copy()
        for l in range(1,len(T)):
            d=root(M[:,l]-C)
            C+=d@d.swapaxes(-1,-2)
        y[j]+=np.trace(C,axis1=-2,axis2=-1)
    return bill(np.sqrt(np.maximum(0,y)),op).sum(axis=1)
def run(work):
    omega=np.arange(0,64,.1)
    e=transform(omega)
    np.testing.assert_allclose(e[0],weights,atol=1.e-12)
    ans={}
    for s in 'ad':
        rows,op=start(work,s)
        g=expansion(s)
        p=pre(rows,op)
        E=e*g
        W=optimize(p,op,E)
        B=bound(rows,op,W)
        zero=bound(rows,op,np.outer(weights*g,weights*g))
        naive=bound(rows,op,np.outer(weights,weights))
        y=bound(rows,op,np.diag(weights*g*g*3))
        old=json.loads((adj/'shape.json').read_bytes())['budgets']['singlet']['matrix'][0 if s=='a'else 2][0]
        diag=dict(total=float(np.linalg.norm(B)),zero=float(np.linalg.norm(zero)),plain=float(np.linalg.norm(naive)),energy=float(np.linalg.norm(y)),reference=old)
        print(s,diag,flush=True)
        ans[s]=dict(diag=diag,degree=B.tolist(),weight=W.tolist())
    return ans
if __name__=='__main__':
    ans=run(Path(sys.argv[1]))
    if '--write'in sys.argv:
        with (here/'dilation.json').open('x')as f:json.dump(ans,f,separators=(',',':'));f.write('\n')
