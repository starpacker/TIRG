"""Highest Y chaos using holomorphic Fourier coefficients. No paths."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import joint as J
from joint import d,ft,h,w,i,j,l
import numpy as np
from scipy.sparse import csr_matrix
from time import perf_counter
# Holomorphic extension in real coordinates. Conjugate Fourier indices now independent.
k=d.k
q=k+4.5
n=123
a,b=np.triu_indices(n)
pair=np.where(a==b,1.,2.)
bins,inv=np.unique(ft.code(d.u[a]+d.u[b]),return_inverse=True)
mat=csr_matrix((pair.astype(complex),(inv,np.arange(len(a)))),shape=(len(bins),len(a)))
ct=bins.searchsorted(ft.code(d.u))
C=mat[ct]
F=(C.multiply(.01*(k[a]+k[b])[None,:])-C.multiply(.01*k[:,None])).tocsr()
idx=bins.searchsorted(ft.code(d.u[:,None]-d.u[None,:]))
uni,sel=np.unique(i,return_inverse=True)
sel=sel.reshape(i.shape)
def peak(Y,ns=4,nt=3,detail=False):
    xy=Y[a]*Y[b]
    c=-d.cubic(mat@xy,Y,idx)/6
    f=F@xy
    out=np.zeros((2,Y.shape[1]))
    fc=F[uni]
    for z,p in zip(*J.nodes(ns)):
        s=h*z
        L=np.exp(-q[:,None]*s)
        y=Y*L
        r=c*L
        t=f*L
        yy=y[a]*y[b]
        y2=mat@yy
        def one(v):return -.5*d.cubic(y2,v,idx[uni])[sel]
        def two(v):return (fc@(y[a]*v[b]+v[a]*y[b]))[sel]
        def prod(v,v1):return v[J.neg,:,:]*v1[J.pos,:,:]+v[J.pos,:,:]*v1[J.neg,:,:]
        g5=one(r)
        g4=one(t)+two(r)
        u=one(y)/3
        v=(fc@yy)[sel]
        h6=prod(g5,y[i])+prod(u,r[i])
        h5=prod(g4,y[i])+prod(v,r[i])+prod(u,t[i])
        def pair(g,Z):
            return np.stack([(g*Y[j]*Y[l]).mean(1),(Z*Y[i]).mean(1)])
        P=np.stack([pair(g5,h6),pair(g4,h5)])
        A=0.
        for vv,uu in zip(*J.nodes(nt)):
            lag=vv*(h-s)
            B,D,e,var=J.coeff(h-s-lag,lag,4.5)
            co=np.stack([B*e[list(J.pos)]*e[list(J.neg)],D*e])
            v0=(P*co[None,:,:,None]).sum((1,2))
            W=np.abs(v0)**2
            M=e[:,None,None]*Y[i]
            U=B[:,None,None]*g5
            lin=D[:,None,None]*h6+(U*M[J.neg,:,:])[J.neg,:,:]+(U*M[J.pos,:,:])[J.pos,:,:]
            for row,(order,num) in enumerate(zip(J.orders,J.counts)):
                zlin=lin[row,order].reshape(num,24//num,-1).sum(1)
                W[1]+=var[row]*(np.abs(zlin)**2).sum(0)/24**2
            A=A+uu*W
        out+=2*(1-z)*p*A
        if detail:return v0
    return out.T

def sample(rng,n,ns=4,nt=3):
    x=rng.normal(size=(n,123,2))
    return peak((x[:,:,0]+1j*x[:,:,1]).T.copy()/np.sqrt(2*ft.q[:,None]),ns,nt)
def check():
    Y=J.gaussian(np.random.default_rng(1075),4)
    mm=4.5
    d.m=mm
    d.q=d.k+mm
    z=J.nodes(4)[0][0]
    s=h*z
    lag=J.nodes(3)[0][-1]*(h-s)
    def value(v):
        Y1=Y*v
        _,o,e=d.drifts(Y1)
        _,(a,b,c,f)=d.evolve(Y1,o,e,s)
        return J.moments(Y1,(np.stack([a,b],axis=1),np.stack([f,c],axis=1)),s,lag,mm)[0]
    t=np.linspace(-1.5,1.5,8)
    coeff=np.linalg.solve(np.vander(t,8,increasing=True),np.array([value(x).ravel() for x in t]))
    want=np.stack([coeff[-1,:4],coeff[-2,4:]])
    diff=abs(peak(Y,detail=True)-want).max()
    print('leading real degree independent norm error',diff)
    assert diff<1.e-11
if __name__=='__main__':
    check()
    start=perf_counter()
    rng=np.random.default_rng(374901)
    data=np.vstack([sample(rng,48) for _ in range(15)])
    print('rms top, ms/node',np.sqrt(data.mean(0)),(perf_counter()-start)*1e3/len(data))
    print('kurtosis',np.mean(data**2,axis=0)/np.mean(data,axis=0)**2)
