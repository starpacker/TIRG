"""Recreate common P@D only once and check pre/post-tilt cache equality bit for bit."""
import sys,os,gc
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
root2=Path(__file__).resolve().parent
sys.path.insert(0,str(root2.parent/'density_lag_two_end'))
import tilt
from tilt import *
from hashlib import sha256
from time import perf_counter
def digest(a):return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def read2(k):return json.loads((root2.parent/(k+'.json')).read_bytes())
def ftab():
    Q={i:np.zeros((32768,8))for i in (24,29,34,88,93,98)}
    phi=np.zeros((32768,8));phi[:,-1]=1
    for (P,R),v in f.vertices().items():
        h=(len(P),len(R))
        if h not in hooks:continue
        def pm(x):return factorial(len(x))//prod(factorial(c)for c in Counter(x).values())
        s=16384+sum(f.ix[j]@[1,32,1024]for j in P)
        w=v*v/(pm(P)*pm(R))
        phi[s,hooks.index(h)]+=w
        for i in R:
            if i in Q:Q[i][s,hooks.index(h)]+=w
    return phi,Q
def process(api,x,h,r,V,mark,phi):
    out=np.zeros((3,64,r,r,8))
    ids=(f.ix.astype('i4')@np.array([1,64,4096],'i4')).astype('i4')
    kin=((q-2974)//9000).astype('i4')
    cov=iv if mark is None else np.r_[iv,mark]
    assert not api.start(ids.ctypes.data,kin.ctypes.data,cov.ctypes.data,phi.ctypes.data,r,out.ctypes.data)
    x.seek(0)
    for j in range(0,len(h),24000):
        p=h[j:j+24000]
        z=np.fromfile(x,dtype='<f8',count=len(p)*r)
        assert len(z)==len(p)*r
        assert not api.process(len(p),V,p.ctypes.data,z.ctypes.data)
    assert not x.read(1)
    api.finish()
    i,j=np.tril_indices(r)
    out[:,:,j,i]=out[:,:,i,j]
    for t,(m,_)in enumerate(branches):
        for j,(a,_)in enumerate(hooks):out[t,:,:,:,j]/=comb(m,a)
    return out
def replay(E,A,work,api,api2,phi,Q):
    name=paircode(E,A)
    z,D=weights2(E,A,f.Nodes(10));r=D.shape[1]
    tag=code(E)
    D0=digest(D)
    assert D0==read2('density_pair_guard/columns')[name]['D']
    with np.load(work/('angles_'+name+'.npz'))as t:
        L=t['L'];G=t['G']
        np.testing.assert_array_equal(z['L'][-1],L)
        assert list(z['labels'])==list(t['labels'])
    V=int(z['V'][0])if len(z['V'])else -1
    del z
    info=json.loads(paths(E)[1].read_bytes())
    h=np.memmap(paths(E)[0],dtype=hdtype,mode='r')
    assert digest(h)==info['sha256']==read2('density_ou_guard/'+tag+'_scalar')['meta']['words']
    out=dict(words=info['sha256'],D=D0,L=digest(L),rows=len(h),rank=r)
    m=sha256();db=sha256()
    with tempfile.TemporaryFile('w+b',prefix='pair-angle-copy-')as x:
        peak=0.
        for j in range(info['parts']):
            data=np.fromfile(base/tag/(str(j)+'.raw'),dtype=rawrow)
            m.update(data.tobytes())
            word=data['i']>>20
            starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1]
            P=csr_matrix((data['v'],data['i']%2**20,np.r_[starts,len(word)]),shape=(len(starts),len(D)))
            X=np.ascontiguousarray(P@D)
            assert np.isfinite(X).all()
            peak=max(peak,float(abs(X).max()))
            db.update(X)
            X.tofile(x)
            del P,data,word,X
        assert x.tell()==len(h)*r*8
        assert m.hexdigest()==read2('density_time_guard/inputs')['keys'][tag]['raw']
        assert peak<1e20
        out.update(raw=m.hexdigest(),X=db.hexdigest(),peak=peak)
        gc.collect()
        normal=process(api,x,h,r,V,None,phi)
        print(name,'plain',np.array_equal(normal,G),round(perf_counter()-start,1),flush=True)
        np.testing.assert_array_equal(normal,G)
        out['G']=digest(G);out['mark']={}
        for i in sorted({idx[v] for v in A}|{122-idx[v]for v in A}):
            post=process(api2,x,h,r,V,i,phi+.025*Q[i])
            actual=(post-normal)/.025
            with np.load(work/('mark'+str(i)+'_'+name+'.npz'))as t:
                ref=t['M']
            print(name,i,np.array_equal(ref,actual),round(perf_counter()-start,1),flush=True)
            np.testing.assert_array_equal(actual,ref)
            out['mark'][str(i)]={'M':digest(actual),'tilted':digest(post)}
    return out
if __name__=='__main__':
    start=perf_counter()
    phi,Q=ftab()
    print('vertices',round(perf_counter()-start,1),flush=True)
    gc.collect()
    work=Path(sys.argv[1]);build2,_=tilt.patch()
    with angular()as api,build2()as api2:
        for A in groups():
            if len(A)!=2:continue
            for E in family(A):
                label=paircode(E,A)
                if '--only'in sys.argv and label not in sys.argv:continue
                audit=replay(E,A,work,api,api2,phi,Q)
                path=root2/(label+'.json')
                if '--write'in sys.argv:
                    with path.open('x')as g:json.dump(audit,g,indent=1);g.write('\n')
                if path.exists():assert json.loads(path.read_bytes())==audit
