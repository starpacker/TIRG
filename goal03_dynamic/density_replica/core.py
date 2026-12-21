"""Camera and normalized cubic comparison under the shared-visible design."""
from pilot import *
from space import gcc,data,ct
from functools import lru_cache
from fractions import Fraction
@lru_cache(None)
def coeffs():
    dec=json.loads((base.parent/'density_stationary_lsi/bins.json').read_bytes())['p']
    vec=sorted(pdict)
    ind={v:i for i,v in enumerate(vec)}
    co={}
    for h,val in dec.items():
        word=np.array([vec[i] for i in bytes.fromhex(h)])
        for p in itertools.permutations(range(3)):
            for s in itertools.product([-1,1],repeat=3):
                t=tuple(sorted(pdict[tuple(r)]for r in word[:,p]*s))
                v=float(Fraction(val))/len(t)
                assert co.setdefault(t,v)==v
    assert len(co)==1+62+len({tuple(sorted((i,j,pdict[tuple(-u[i]-u[j])])))for i in range(123) for j in range(123)if tuple(-u[i]-u[j]) in pdict})
    return co
def table(arm=0):
    co=coeffs()
    cam,hid,tri,rows=plans(arm)
    quad=np.array([co[tuple(sorted((i,pdict[tuple(-u[i])]))) ] for i in v])
    lin=co[0,]-3*sum(co[tuple(sorted((0,i,pdict[tuple(-u[i])])))]/q[i]for i in v)
    s=np.r_[alpha,center,-(quad/q).sum(),lin,(1/q[hid]).sum()/2,quad].astype('<f8')
    for row in tri:
        i,j,l=[int(z)for z in row[:3]]
        d=1 if i==l else (3 if i==j or l==j else 6)
        row[3]+=co[i,j,l]*d*(2 if i else 1)
    rowidx=[list(cam[:3]).index(i)for i in rows[:,0]]
    rows[:,0]=rowidx
    l=np.array([len(tri),len(rows),0,arm],'<i4')
    assert len(tri)<1500 and len(rows)<180
    T=np.zeros((1500,4));T[:len(tri)]=tri
    R=np.zeros((180,5));R[:len(rows)]=rows
    ref=realspace(modes(np.eye(123)[cam]),v).copy(order='C')
    return data()+b''.join(x.tobytes()for x in (s,l,T,R,ref))
class Engine:
    def __init__(self,arms=(0,)):
        self.d,self.clean=gcc(base/'field.c')
        self.d.block.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
        self.d.block.restype=None
        self.tables={a:table(a)for a in arms}
    def run(self,z,arm=0):
        z=np.ascontiguousarray(z,dtype='d')
        out=np.empty((len(z),13))
        assert z.shape==(len(z),123)
        self.d.block(self.tables[arm],len(z),z.ctypes.data,out.ctypes.data)
        return out
def verify(instance,arm):
    z=np.random.default_rng(21344).normal(size=(170,123))/np.sqrt(q)
    z[:20]*=2
    ref=evalrow(z,plans(arm))
    t=modes(z)
    corr=np.zeros(len(z),complex)
    for H,d in coeffs().items():
        term=t[:,H].prod(axis=1)
        if len(H)==2:term-=1/q[H[0]]
        if len(H)==3:
            for i,j,l in [(0,1,2),(0,2,1),(1,2,0)]:
                if (u[H[i]]==-u[H[j]]).all():term-=t[:,H[l]]/q[H[i]]
        mult=1 if H[0]==H[-1] else len(H) if len(set(H))==2 else 6
        corr+=d*term*mult
    rad=np.sqrt(.025*(z[:,0]+b)**2+np.sum(z[:,1:]**2,axis=1))
    exc=np.maximum(0,rad-3.5)
    ref[:,0]+=corr.real-10.25*(exc**3/3+1.75*exc**2)
    assert np.max(abs(corr.imag))<1e-13
    ans=instance.run(z,arm)
    print(arm,np.max(abs(ans-ref),0),flush=True)
    assert abs(ans-ref).max()<2e-11
if __name__=='__main__':
    import time
    r=Engine((0,1))
    for arm in range(2):verify(r,arm)
    g=np.random.default_rng(1281)
    z=g.standard_normal((16384,123))/np.sqrt(q)
    now=time.time()
    out=r.run(z)
    print(time.time()-now,np.exp(out[:,0]).mean(),np.exp(out[:,0]).max())
    r.clean()
