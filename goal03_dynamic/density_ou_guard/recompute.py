"""Check spectral residuals using binary64 positive envelopes and Wick operations."""
from guarded_times import *
from math import comb,factorial,prod
from fractions import Fraction as F
import ctypes as ct
from time import perf_counter
import gc
def channels(E):
    return old.f.Nodes(10)
def keyname(key):
    i,b,r,m=key
    return f.abc[i]+':'+code(b)+':'+code(r)+':'+str(m)
def energy(h,n,B,mask):
    # Sum q_j after protecting the differentiated slot. Also return full gradient
    # weights when it is taken after ordinary read multiplication.
    vec=old.q.astype(int)
    ids=np.r_[vec,np.zeros(133,dtype=int)]
    lam=ids[h].sum(axis=1)
    idx1=[idx[b]if mask>>j&1 else 122-idx[b]for j,b in enumerate(B)]
    cnt={i:(h==i).sum(axis=1) for i in set(idx1)}
    def factor(g):
        out=1;den=1
        for j,x in enumerate(idx1):
            plus=bool(mask>>j&1)
            t=idx1[:j].count(x)
            v=cnt[x]-int(g==x)+(1+t if plus else -t)
            out=out*np.maximum(v,0)
            den*=int(vec[x])
        return out*1000**len(B)/den
    M=factor(-1)
    # Avoid subtraction when a protected position is the only admissible annihilation.
    w=(lam-sum(cnt[x]*int(vec[x])for x in cnt))*M
    for i in cnt:w+=vec[i]*cnt[i]*factor(i)
    d0=n.astype(int)-1+sum(1 if mask>>j&1 else -1 for j in range(len(B)))
    v=(lam+sum((1 if mask>>j&1 else -1)*int(vec[x])for j,x in enumerate(idx1)))*M
    assert np.min(v)>=0 and np.min(w)>=0 and (d0<=6).all()
    assert not w[d0<0].any()
    return d0,w*.001,v*.001
def solve(api,E,src):
    t0=perf_counter()
    label=code(E)
    C,meta=weights(E,src,channels(E))
    dest,note=paths(E);info=json.loads(note.read_bytes())
    assert info['sha256']==sha256(dest.read_bytes()).hexdigest()
    words=np.memmap(dest,mode='r',dtype=hdtype)
    offset=0
    m={k:np.zeros((6,8,9)if k[1]else (7,25))for k in C}
    maxdepth=maxvisit=0
    hh=sha256()
    for j in range(info['parts']):
        data=np.fromfile(base/label/(str(j)+'.raw'),dtype=rawrow)
        hh.update(data.tobytes())
        tags=data['i']>>20;ind=data['i']%(1<<20)
        start=np.r_[0,np.flatnonzero(tags[:-1]!=tags[1:])+1]
        w=words[offset:offset+len(start)]
        offset+=len(w)
        assert len(w)==len(start) and max(w['n'])+len(E)<=8
        packed=np.zeros(len(w),dtype=np.uint64)
        for u in range(6):packed=np.where(u+1<w['n'],128*packed+1+w['h'][:,u],packed)
        assert np.array_equal(packed,tags[start])
        ends=np.r_[start,len(ind)]
        maxdepth=max(maxdepth,int(np.diff(ends).max()))
        for l in range(0,len(w),26000):
            s=slice(l,l+26000)
            pos=ends[l:l+26001]
            sub=slice(pos[0],pos[-1])
            matrix=csr_matrix((data['v'][sub],ind[sub],pos-pos[0]),shape=(len(pos)-1,meta['columns']))
            positive=matrix.copy();positive.data=abs(positive.data)
            for key,A in C.items():
                i,b,r,t=key
                y=matrix@A.T
                y[:,-1]=positive@A[-1]
                assert np.isfinite(y).all() and (abs(y[:,:-1])<=4.01*y[:,-1:]).all()
                if b:
                    # This is the unaltered fixed-momentum block kernel, with
                    # standalone 18-node spectra and zeroed reference diagnostics.
                    u=np.zeros((len(y),22))
                    u[:,3:]=y
                    assert not api.batch(w[s].ctypes.data,len(y),u.ctypes.data,idx[i],
                        sum(int(block.mom[idx[k]])for k in b),idx[r[0]]if r else -1,int(t),
                        3-len(b),block.kernel(b).ctypes.data,m[key].ctypes.data)
                else:
                    order,a,c=energy(w['h'][s],w['n'][s],r,t)
                    for d0 in set(order):
                        if d0<0:continue
                        hit=order==d0
                        m[key][d0,:24]+=a[hit]@np.square(y[hit])
                        m[key][d0,-1]+=c[hit]@np.square(y[hit,-1])
        del data,tags,ind,positive,matrix
    assert offset==len(words) and maxdepth<=11000 and offset<2_000_000
    assert all(np.min(v)>=0 and np.isfinite(v).all()for v in m.values())
    meta.update(records=offset,raw=hh.hexdigest(),words=info['sha256'],max_depth=maxdepth)
    print(label,'rows',offset,'largest row',maxdepth,'sec',round(perf_counter()-t0,2),flush=True)
    # Keep the absolute envelope and each Chebyshev coefficient separate.
    rows={keyname(k):(v.tolist() if not k[1] else v[:,:,[3,6]].tolist()) for k,v in m.items()}
    return dict(meta=meta,terms=rows)
def run():
    with block.setup()as api:
        for E,src in groups().items():
            name=code(E)
            if '--only'in sys.argv and name not in sys.argv[1:]:continue
            path=root/(name+'_scalar.json')
            x=solve(api,E,src)
            if '--write'in sys.argv:
                with path.open('x')as file:json.dump(x,file,separators=(',',':'));file.write('\n')
            saved=json.loads(path.read_bytes())
            assert saved['meta']==x['meta']
            for t,v in x['terms'].items():np.testing.assert_allclose(v,saved['terms'][t],rtol=1e-12,atol=1e-40)
            gc.collect()
if __name__=='__main__':run()
