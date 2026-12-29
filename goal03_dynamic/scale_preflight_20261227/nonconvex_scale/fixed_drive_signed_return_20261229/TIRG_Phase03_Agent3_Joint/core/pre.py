import numpy as np
from scipy.sparse.linalg import gmres
from scipy.sparse import csc_matrix
import sys
def lookup(ids):
    ix=ids.argsort()
    v=ids[ix]
    def idx(x):
        i=ix[np.minimum(len(ids)-1, v.searchsorted(x))]
        return np.where(ids[i]==x,i,-1)
    return idx
def load(filename):
    w=np.fromfile(filename,'u8,f8,f8')
    return w['f0'],(w['f1']+w['f2'])/2

def blocks(fn,typ):
    a=np.memmap(fn,typ,'r')
    for i in range(0,len(a),1000000):yield a[i:i+1000000]

def solve(keys,data,sources,scale):
    ix=lookup(keys); n=len(keys)
    A=csc_matrix((n,n))
    for d in blocks(data,'u8,i8,i4,i4'):
        ii=ix(d['f0']);good=ii>=0
        A+=csc_matrix((-d['f1'][good].astype(float)/scale,(ii[good],d['f2'][good])),shape=A.shape)
    key,val=sources
    b=np.zeros(n);ii=ix(key)
    good=ii>=0;b[ii[good]]=val[good]
    sol,rc=gmres(A,b,rtol=2e-13)
    assert rc==0
    print('size',n,'A nnz',A.nnz)
    return sol
if __name__=='__main__' and sys.argv[1]=='prepare':
    ids=np.fromfile('pressure_keys','u8')
    src=load('ddiv')
    x=solve(ids,'PL',src,3e14)
    L=np.fromfile('PL','u8,i8,i4,i4')
    H=np.fromfile('PH','u8,i4,i4')
    yy=np.unique(np.r_[src[0],L['f0'],H['f0']])
    ix=lookup(yy);co=np.zeros(len(yy))
    co[ix(src[0])]=src[1]
    np.add.at(co,ix(L['f0']),L['f1']/3e14*x[L['f2']])
    for j in range(0,len(H),1000000):
        d=H[j:j+1000000]
        np.add.at(co,ix(d['f0']),d['f2']/1500*x[d['f1']])
    del H,L
    co[ix(ids)]=0;co[0]=0
    np.stack([yy,co.view('u8')],axis=1).tofile('weights')
    x.tofile('pilot')
if __name__=='__main__' and sys.argv[1]=='trial':
    ids=np.fromfile('acols','u8')
    x=solve(ids,'AL',load('ddiv'),3e14)
    x.tofile('a0')
