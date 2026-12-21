"""Weighted pre-D3 estimates for the A1 ten-point branch, with no orthogonality assumption on QR/SVD."""
from pathlib import Path
import os,sys,json
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
home0=Path(__file__).resolve().parent
sys.path.insert(0,str(home0.parent/'density_lag_onepair'))
from input6 import *
from lag import profile
from hashlib import sha256
guard=home0.parent/'density_time_guard'
opfile=json.loads((guard/'absolute.json').read_bytes())
op=np.array(opfile['matrix'])/opfile['scale']
mass=json.loads((guard/'mass.json').read_bytes())
def reach(V,h,m,mask):
    # U operator on rank h. Distinct early labels have no mutual contractions.
    target=m+len(V)-2*mask.bit_count()
    if target<=0 or target>=len(op):return 0.
    x=op[target,h]
    if not x:return 0.
    for j,b in reversed(list(enumerate(V))):
        a=1 if mask>>j&1 else -1
        x*=sqrt(max(target,target+a)/f.q(b))
        target+=a
    assert target==m
    return x
def factors(E,g,V,one,rh,ang):
    key=code(E)
    D6,L6,loss=temporal(g,V)
    tags,L,D,S=profile(g,V)
    with np.load(one/(key+'_compressed.npz'))as z:
        assert np.array_equal(L6,z['L'])
    with np.load(rh/(key+'.npz'))as z:
        assert np.array_equal(L[:,:,:30,:8],z['L'])
    with np.load(ang/(key+'_angular.npz'))as z:
        assert np.array_equal(L[-1,:,:30,:8],z['L'])
    return D6,L6,D[:,:8],L[:,:,:30,:8],np.array(tags)
def digest0(X):
    return sha256(np.ascontiguousarray(X)).hexdigest()
def calculate(E,i,V,g,one,rh,ang):
    key=code(E)
    U=np.vstack(list(g.values()))
    source=np.array([a[0]for a in json.loads((base/key/'vals.json').read_bytes())])
    B=np.array(mass[key]).T
    assert B.shape[0]==8 and source.min()==0 and source.max()+1==B.shape[1]
    assert len(source)==U.shape[1]
    D6,L6,D,L,tags=factors(E,g,V,one,rh,ang)
    print(key,D6.shape,D.shape,flush=True)
    # Account separately for columns entering from each presource.
    store=np.zeros((3,10,30))
    for m in range(1,10):
        rates=2.974*m+9*np.arange(1,9*m+1)
        for mask in range(1<<len(V)):
            upper=np.array([reach(V,h,m,mask)for h in range(8)])@B
            if not upper.any():continue
            C=np.concatenate([moments(*k,mask,rates)for k in g],axis=-1)[:,:30]
            if m>=6:
                D0,W=(D6,L6[mask])if m==6 else(D,L[mask,tags[:,0]==m])
                assert W.shape==(9*m,30,D0.shape[1])
            which=np.flatnonzero(upper)
            for j in range(0,len(source),700):
                lim=slice(j,j+700)
                decomp=abs(C)@abs(U[:,lim])
                if m>=6:
                    ds=D0[lim].T
                    residual=abs(C@U[:,lim]-W@ds)
                    cost=abs(W)@abs(ds)
                else:residual=np.zeros_like(decomp);cost=decomp
                # Max kinetic selection acts before the unweighted third vertex.
                # For a given (mask,m), no source enters two kinetic labels of
                # the same output word. The envelope below is uniform in K.
                for s in which:
                    idx0=np.flatnonzero(source[lim]==s)
                    if not len(idx0):continue
                    for k0,tab in enumerate((decomp,residual,cost)):
                        tmp=tab[:,:,idx0].max(axis=(0,2))
                        top[k0,s]=np.maximum(top[k0,s],tmp)
                if j+700>=len(source):
                    store[:,m]+=np.einsum('r,krs->ks',upper,top)
                    top[:]=0.
    return dict(D6=digest0(D6),D8=digest0(D),U=digest0(U),cost=store.tolist())
def run(one,rh,ang):
    global top
    q={}
    for E,i,V,g in branches():
        top=np.zeros((3,len(mass[code(E)]),30))
        d=calculate(E,i,V,g,one,rh,ang)
        print(code(E),np.array(d['cost']).max(axis=2),flush=True)
        q[code(E)]=d
    return q
if __name__=='__main__':
    q=run(*(Path(t)for t in sys.argv[1:4]))
    p=home0/'columns.json'
    if '--store'in sys.argv:
        with p.open('x')as h:json.dump(q,h,separators=(',',':'));h.write('\n')
    if p.exists():
        prior=json.loads(p.read_bytes())
        for tag,v in q.items():
            for k in ['D6','D8','U']:assert v[k]==prior[tag][k]
            np.testing.assert_allclose(v['cost'],prior[tag]['cost'],rtol=1.e-6,atol=1.e-12)
