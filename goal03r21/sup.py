"""Positive polynomial envelopes of the exact loss; deterministic once input bounds hold."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import major as m
import numpy as np
from functools import lru_cache
from pathlib import Path
home=Path(__file__).resolve().parent
n=320*512
ranks=np.array([0,3,8,20,64])
levels=np.array([3795,3677,3575,3440,3215])
# d=white length, r=unweighted length squared divided by d².
# columns of the source: 1,g0,∥N∥²,op²,R,H,f,g,C3,C4.
# f+g*r is a supporting lower bound on the dissipation.
@lru_cache(None)
def linear(rgrid,dgrid,far):
    a,b,c,L=.05,3.,6.,.005
    def matrix(row):
        z,G,N,U,D,H,f,g,t3,t4=row
        P=m.coeff(G,N,U,D,H,f,g,a,b,c,L*z,t3,t4,.0000273*z)
        if far:
            P[2,4]+=a*L*z
            P[3,6]+=a*b*L*z
        return P
    A=np.vstack([m.bern(x,y,4) for x,y in zip(rgrid,rgrid[1:])])
    B=m.mat(list(dgrid))
    F=np.array([(A@matrix(row)@B.T).ravel() for row in np.eye(10)])
    # magnitude budget before cancellations, incl formulation of negative terms
    W=np.array([(A@abs(matrix(row))@B.T).ravel() for row in np.eye(10)])
    ix=(np.arange(F.shape[1])%len(B))>=len(B)-8
    return F,W,ix
def arrays(X,t,kind=0):
    Y=X+1.e-6
    g=Y[:,0]
    H=np.maximum(Y[:,2],0)
    h=np.maximum(2*H,-X[:,3]+1.e-6)
    op=Y[:,6]
    d3=Y[:,4]
    d4=Y[:,5]
    R=Y[:,7]
    N=Y[:,13]
    if kind==0:
        f=X[:,16]-1.e-6
        u=0.
    elif kind==1:
        f=X[:,17]-1.e-6
        u=-.8
    else:
        dr=Y[:,8:13]@(t**np.arange(1,6,dtype=float))
        dn=t*(Y[:,14]+t*Y[:,15])
        G=g+h*t+3*d3*t*t+4*d4*t**3+5*.0000273*t**4+.05*dr
        H=H+3*d3*t+6*d4*t*t+10*.0000273*t**3
        d3=d3+4*d4*t+10*.0000273*t*t
        d4=d4+.0001365*t
        g=G
        R=R+dr
        N=N+dn
        op=op+dn
        if kind==2:
            f=X[:,18]-1.e-6-.04058*t
            u=-1+(.04058*2.974-.04)*t
        else:
            # Bound scaled by (t_actual/6)^16 at d=(t_actual/6)^2 d0
            assert t==6
            f=np.minimum(X[:,18]-1.e-6,0)-.04058*t
            u=-1.
    return np.column_stack([np.ones(len(f)),g,N*N,op*op,R,H,f,np.full_like(f,u),d3,d4])
def bounding(A,far=False,refine=0):
    rgrid=((1/84,.337),(1/84,.08,.2,.337),tuple(np.geomspace(1/84,.337,10)))[refine]
    dgrid=(0.,.2,.45,1.,2.,4.,8.,16.,32.,64.,130.,260.,520.,1100.,3000.) if not far else (0.,10.,30.,100.,300.,1000.,3000.,10000.,30000.,100000.,300000.)
    if refine==2:dgrid=(0.,*np.geomspace(.07,dgrid[-1],55))
    Z,absZ,ix=linear(rgrid,dgrid,far)
    # round in unfavorable direction on every transformed column
    up=Z+1.e-9*absZ
    down=Z-1.e-9*absZ
    def calc(cols):
        x=A@up[:,cols]
        # only columns 6 and 7 may be negative
        x+=np.minimum(A[:,6:8],0)@(down[6:8,cols]-up[6:8,cols])
        return x.max(1)
    data=calc(~ix)
    data[calc(ix)>0]=np.inf
    return np.maximum(data,0)+1.e-9
def cap(X):
    return np.minimum.reduce([bounding(arrays(X,0,i),refine=1) for i in [0,1]]+[np.full(len(X),2.)])
def ranking(X,t,far=False):
    data=arrays(X,t,3 if far else 2)
    a=np.concatenate([bounding(data[j:j+2048],far) for j in range(0,len(X),2048)])
    # Tighten only important rows. All returned prices still majorize.
    for level,k in [(1,1024),(2,220)]:
        if k>len(a):continue
        i=np.argpartition(-a,k-1)[:k]
        b=[]
        for j in range(0,k,16):
            b.extend(bounding(data[i[j:j+16]],far,level))
        a[i]=np.minimum(a[i],b)
    return a
def one(X,i):
    t=min(i/8,6.)
    vals=ranking(X,t,i==49)
    return -np.partition(-vals,ranks)[ranks]
def run(X,which):
    V=np.stack([one(X,i) for i in which])
    return V
if __name__=='__main__':
    import sys,time
    file=home/'static.npy'
    if '--pilot' in sys.argv:file=home/'warm.npy'
    X=np.load(file)
    if '--pilot' in sys.argv:
        X[:,-1]=.61
    else:
        assert X.shape==(n,19) and np.isfinite(X).all()
    start=time.perf_counter()
    y=np.concatenate([cap(x) for x in np.array_split(X,max(1,len(X)//512))])
    print('capped, transformed',y.mean(),(-np.log1p(-y/2.5)*2.5).mean(),y.max(),time.perf_counter()-start,flush=True)
    data=[]
    for i in range(1,50):
        v=one(X,i)
        print('t',i,v,time.perf_counter()-start,flush=True)
        data.append(v)
    if '--pilot' not in sys.argv:np.savez(home/'loss.npz',rank=np.array(data),cap=y)
