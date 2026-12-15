"""Conditional polynomial nuisance removal for the A quartet.
Deterministic Gaussian auxiliary calibration. No physical samples or paths.
"""
import os
for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np
from math import comb
from itertools import product,combinations,permutations
from scipy.linalg import solve_triangular

X=np.array([[1,0,0],[1,2,0],[-1,-1,0],[-1,-1,0]])
idx=np.array([t for t in product(range(5),repeat=4)
              if t[2]<=t[3] and t<(4-t[0],4-t[1],4-t[3],4-t[2])])
assert len(idx)==186
both=np.vstack((idx,4-idx[:,[0,1,3,2]]))
wave=lambda x:int(x@x)
k=np.array(list(map(wave,X)))
h=.001
g=.02
q=2.67+9*np.arange(10)
a=1-h*q
v=2*h/(1-a*a)
times=np.arange(17)
r=np.maximum(times[:,None]-times-1,0)
R=a[:,None,None]**r*(times[:,None]>times)
C=v[:,None,None]*a[:,None,None]**abs(times[:,None]-times)
D=C-v[:,None,None]*a[:,None,None]**(times[:,None]+times)
A=a[:,None]**times
def anti(x):
    return x[:186]-x[186:]
def clock(p):
    n=np.array(list(product(range(5),repeat=4)))
    prob=np.array([comb(4,u)*p**u*(1-p)**(4-u) for u in range(5)])[n].prod(1)
    mask=(prob>0)
    t=np.column_stack((np.zeros(mask.sum(),int),n[mask].cumsum(1)))
    return prob[mask],t[:,both].transpose(2,0,1)
def covariance(p,noise):
    # First correlate against the conjugate. Positive and negative sectors
    # cannot contract with themselves. There are two b-pairings.
    def part(L,M):
        out=np.zeros((len(L),len(M)))
        for order in ([0,1,2,3],[0,1,3,2]):
            loc=M[:,order]
            val=np.ones_like(out)
            for j in range(4):
                val*=v[k[j]]+noise[k[j]]*(L[:,j,None]==loc[:,j])
            for t in range(4):
                u=np.ones_like(out)
                for j in range(4):
                    u*=np.where((L[:,j,None]<=t)!=(loc[:,j]<=t),a[k[j]],1.)
                val*=(1-p+p*u)**4
            out+=val
        return out
    return part(idx,idx)-part(idx,both[186:])

def operator(p,allrows=False):
    # One factor per frame gap and current subset. Repeated b legs pooled.
    S=both[:,None,:]>np.arange(4)[None,:,None]
    lam=lambda b:1-p+p*np.where(b,a[k],1).prod(2)
    fw,bw=lam(S),lam(~S)
    launch=anti(np.prod(fw**4,axis=1))
    cols=[launch]
    for j in range(4 if allrows else 2):
        z=np.prod(bw[:,:j]**4,axis=1)*np.prod(fw[:,j+1:]**4,axis=1)
        code=S[:,j,:]@np.array([6,3,1,1])
        cols.extend(anti(z*(code==t)) for t in range(12))
    return np.column_stack(cols)

def response(prob,t):
    # Wick contractions at two insertion vertices. Both graphs are trees.
    value=np.zeros_like(t[0],float)
    def vec(i,j):
        return (R[k[i],:,None,:]*C[k[j],None,:,:]).reshape(289,17)
    def key(i,j):
        return 17*t[i]+t[j]
    for i,j in combinations(range(4),2):
        for l,m in permutations(set(range(4))-{i,j}):
            z=X[i]+X[l]
            b=wave(z)
            if b>9:continue
            K=vec(i,l)@C[b]@vec(j,m).T
            value+=4*81*(X[l]@z)*(-X[m]@z)*K[key(i,l),key(j,m)]
    for i,j in permutations(range(4),2):
        l,m=sorted(set(range(4))-{i,j})
        z=X[i]+X[j]
        b=wave(z)
        if b>9:continue
        Y=(C[k[l],:,None,:]*C[k[m],None,:,:]).reshape(289,17)
        K=vec(i,j)@R[b]@Y.T
        value+=4*81*(X[j]@z)*(-X[l]@X[m])*K[key(i,j),key(l,m)]
    if prob is None:
        return anti(value.T).T*(g*h)**2
    return anti(prob@value)*(g*h)**2

def design(prob,t,retain=None):
    # Each column is one nuisance coefficient. Identical legs b are pooled.
    # Arrays before contracting have only 17 rows indexed by a split time.
    rows={}; d={};r={}
    P=np.prod([A[k[i],t[i]] for i in range(4)],0)
    rows['launch']=anti(prob@P)
    for i in range(4):
        b=min(i,2)
        z=R[k[i],t[i]]*(P/A[k[i],t[i]])[:,:,None]
        key='no'+str(b)
        d[key]=d.get(key,0)+np.einsum('o,ofu->fu',prob,z,optimize=True)
        for j in range(4):
            if j==i:continue
            # The only external pair that contracts is a split leaf vs j.
            y=D[k[j],t[j]]/A[k[j],t[j]][:,:,None]
            u=z*y
            key=('one',b,min(j,2))
            r[key]=r.get(key,0)+np.einsum('o,ofu->fu',prob,u,optimize=True)
            for l in range(j+1,4):
                if l==i:continue
                m=6-i-j-l
                y2=D[k[l],t[l]]/A[k[l],t[l]][:,:,None]
                z2=(u*y2)@A[k[m]]
                akey='two'+str(min(m,2))
                rows[akey]=rows.get(akey,0)+anti(prob@z2)
                if m>l:
                    y3=D[k[m],t[m]]/A[k[m],t[m]][:,:,None]
                    rows['three']=rows.get('three',0)+anti(prob@((u*y2*y3).sum(2)))
    raw=[rows['launch'][:,None]]
    nob=np.hstack([anti(z)[:,:16] for z in d.values()])
    # One contraction with quadratic force. Group by hidden triangle.
    tri={}
    for (_,i,j),z in r.items():
        m=wave(X[i]+X[j])
        if m>9:continue
        left=list(k)
        left.remove(k[i]);left.remove(k[j])
        K=tuple(sorted(left+[m]))
        tri[K]=tri.get(K,0)+anti(z)@A[m]*(18*(X[j]@(X[i]+X[j])))
    first=np.column_stack(list(tri.values()))
    if retain is not None:
        retain.update({j:anti(d['no'+str(j)]) for j in (0,1,2)})
        retain.update({tuple(map(int,j)):v for j,v in tri.items()})
    one=np.hstack([anti(z)[:,1:16] for z in r.values()])
    extra=np.column_stack([y for name,y in rows.items() if name!='launch'])
    return {'none':np.empty((186,0)),
            'harmonic':raw[0],
            'degree2':np.hstack(raw+[nob,first]),
            'degree3':np.hstack(raw+[nob,one,extra])}

def projections(p=.94):
    print('Acceptance',p,flush=True)
    prob,t=clock(p)
    noise=np.full(10,.001)
    cov=covariance(p,noise)
    L=np.linalg.cholesky(cov)
    white=lambda Y:solve_triangular(L,Y,lower=True)
    sig=response(prob,t)
    y=white(sig)
    print('largest symmetrized time placement',float(max(abs(sig))))
    out={}
    terms=design(prob,t)
    terms['operator']=operator(p)
    terms['operator2']=np.column_stack([operator(p),terms['degree2']])
    terms['operator3']=np.column_stack([operator(p),terms['degree3']])
    for key,Z in terms.items():
        z=white(Z)
        norm=np.linalg.norm(z,axis=0)
        z=z[:,norm>1e-13]/norm[norm>1e-13]
        U,s,V=np.linalg.svd(z,full_matrices=False)
        print(key,'columns',Z.shape[1],end=' ')
        for cutoff in (1e-8,1e-11,1e-13):
            Q=U[:,s>cutoff]
            r=y-Q@(Q.T@y)
            mag=np.linalg.norm(r)
            w=solve_triangular(L.T,r/mag)
            err=np.max(abs(w@Z)) if Z.size else 0
            print('rank',Q.shape[1],'amplitude %.7g'%mag,'nuisance %.3g'%err,end=' / ')
        print('',flush=True)
        out[key]=w
    return cov,sig,out
if __name__=='__main__':
    for p in (1.,.94):
        projections(p)
