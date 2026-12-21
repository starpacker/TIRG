"""Explicit ordered triples, observed occupancy, and all old/new subsets."""
from tilt import *
from itertools import combinations
def single(api,Q,n,V,mark):
    h=np.array([29,29,61,93,88,98][:n],dtype='u1')
    S=np.zeros(1,hdtype)
    S['n'][0]=len(h);S['h'][0,:len(h)]=h
    x=np.ones(1)
    W=np.zeros((3,64,8))
    phi=forces()+inc*Q[mark]
    xyz=np.ascontiguousarray(f.ix@[1,64,4096],np.int32)
    fine=np.ascontiguousarray(f.ix@[1,32,1024],np.int32)
    kin=((q-2974)//9000).astype('i4')
    cov=np.r_[iv,mark]
    assert not api.start(xyz.ctypes.data,kin.ctypes.data,cov.ctypes.data,phi.ctypes.data,1,W.ctypes.data)
    assert not api.process(1,V,S.ctypes.data,x.ctypes.data)
    api.finish()
    table=np.zeros_like(W)
    lut=np.full(100001,-1,dtype='i4');lut[50000+xyz]=np.arange(123)
    for j,t in enumerate(h):
        leg=list(np.delete(h,j))
        repeat=leg.count(V)+1
        if V>=0:leg.append(V)
        l=len(leg);e=kin[leg].sum()
        for d in [2,3]:
            if l+d<7:continue
            k=branches.index((l+d,d))
            u=xyz[t]-xyz
            if d==3:u=u[:,None]-xyz
            rem=lut[50000+u]
            coords=np.nonzero(rem>=0)
            J=np.column_stack([*coords,rem[coords]])
            T=np.c_[np.tile(leg,(len(J),1)),J]
            g2=np.ones(len(J))/36 if d==3 else (-.412-.18*(f.ix[J[:,0]]*f.ix[J[:,1]]).sum(axis=1))**2
            val=g2*iv[J].prod(1)/iv[t]*factorial(l+d)/factorial(l)
            if V>=0:val*=repeat*iv[V]
            val*=(1+inc)**(T==mark).sum(1)
            for ix,(a,b)in enumerate(hooks):
                r=list(combinations(range(l+d),a))
                p=fine[T][:,np.array(r,dtype=int)].sum(-1)
                table[k,e,ix]+=val@phi[16384+p,ix].sum(1)
    assert np.max(abs(W-table))<1e-11*np.max(abs(W))
    return dict(n=n,V=V,mark=mark,cells=int(np.count_nonzero(table)),relative=float(np.max(abs(W-table)/np.maximum(1.e-11,abs(table)))))
def runcheck():
    Q=fresh()
    build,_=patch()
    with build()as api:
        check=[single(api,Q,n,j,k)for n,j,k in [(6,-1,29),(5,29,93),(5,29,29),(5,-1,61)]]
    assert max(y['relative']for y in check)<1.e-10
    return check
if __name__=='__main__':print(json.dumps(runcheck(),indent=1))
