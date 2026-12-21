"""Independent signed reverse lookup. Reconstruct selected rows without scanning high ranks."""
from pathlib import Path
import sys,struct,gzip
from hashlib import sha256
from math import factorial,isqrt
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_phase_audit'))
from expand import *
def read(root,name):return json.loads((root/(name+'.json')).read_bytes())
def save(name,z):
    p=base/(name+'.json')
    if p.exists():assert json.loads(p.read_bytes())==json.loads(json.dumps(z))
    else:
        with p.open('x')as f:json.dump(z,f,indent=1);f.write('\n')
def pack(H):
    y=np.zeros(len(H),np.int64)
    for c in H.T:y=y*128+c
    return y
def hashes(H):
    st=np.zeros(len(H),np.int32)
    tables={}
    for d in range(1,7):
        ind=np.array([j for j,h in enumerate(H)if len(h)==d],np.int32)
        mat=np.array([list(H[i])for i in ind],np.uint8)
        rows=np.empty((48,len(ind)),np.int64)
        key=pack(mat)
        for j,P in enumerate(G):
            y=pack(np.sort(np.frombuffer(P,'u1')[mat],axis=1))
            assert np.all(y>=key)
            st[ind]+=y==key
            rows[j]=(y<<18)+ind
        flat=rows.ravel()
        flat.sort()
        w=np.r_[True,np.diff(flat)!=0]
        w=flat[w]
        assert np.all(w[1:]>>18>w[:-1]>>18)
        assert len(w)==read(here,'counts')['oriented'][d]
        tables[d]=w
        del rows,flat,w
    assert np.all(st>0)and np.all(48%st==0)
    return tables,st
def pos(tab,H):
    y=pack(np.sort(H,axis=1))
    data=tab[H.shape[1]]
    a=data[np.searchsorted(data,y<<18)]
    assert np.array_equal(a>>18,y)
    return a&((1<<18)-1)
m=np.array([x+64*y+4096*z for x,y,z in V],np.int64)
id4=np.full(2*85000+1,-1,np.int32)
id4[85000+m]=np.arange(123)
def inputs(root):
    ex=read(root,'exact')
    data=(root/'keys.bin').read_bytes()
    assert sha256(data).hexdigest()==ex['keys']
    H=[data[i:i+6].rstrip(b'\xff')for i in range(0,len(data),6)]
    assert len(set(H))==len(H)==177558
    assert all(sum(m[j]for j in h)==0 and 1<=len(h)<=6 for h in H)
    names=[c+d for c in 'AB'for d in ('plus','minus')]
    t=np.load(root/'low.npz',allow_pickle=False)
    X=np.array([t[n]for n in names])
    assert X.shape==(4,len(H)) and X.dtype==np.float64
    assert all(sha256(x.tobytes()).hexdigest()==ex[n]['input']for x,n in zip(X,names))
    return H,names,X
def high(root,tab,st,X,n,words=None):
    info=read(root,'high'+str(n))
    path=root/('selected%d.bin'%n)
    if words is None:
        b=path.read_bytes()
        assert sha256(b).hexdigest()==info['sha']
        r=np.frombuffer(b,'8u1,4i8,i4,i4')
    else:
        r=np.zeros(info['kept'],'8u1,4i8,i4,i4')
        r['f0'][:,:n]=np.array([list(h)for h in sorted(words)if len(h)==n],np.uint8)
    assert r.shape==(info['kept'],)
    H=r['f0'][:,:n]
    assert np.all(np.diff(H.astype('i4'),axis=1)>=0)and np.all(m[H].sum(axis=1)==0)
    key=pack(H)
    assert len(np.unique(key))==len(H)
    stab=np.zeros(len(H),np.int32)
    for g in G:
        y=pack(np.sort(np.frombuffer(g,'u1')[H],axis=1))
        assert np.min(y-key)>=0
        stab+=y==key
    assert np.all(stab>0)and np.all(48%stab==0)
    o=48//stab
    mass=o*np.array([prod(factorial(v)for v in Counter(h).values())for h in H])
    if words is not None:r['f3']=mass
    assert np.array_equal(mass,r['f3'])
    powers=np.array(E,'i4')[H].sum(axis=1)
    assert np.max(powers)<=(20 if n==7 else 18)
    assert np.all(powers%2==0)
    # Reverse construction keeps the last occurrence of each selected letter.
    factors=np.zeros((len(H),4),dtype=object)
    charge=np.zeros(len(H),np.int64)
    Z=np.rint(X.T*(1<<38)).astype('i8').astype(object)
    count=0
    for d in ([2,3]if n==7 else [3]):
        for S in combinations(range(n),d):
            rem=[i for i in range(n)if i not in S]
            mask=np.ones(len(H),bool)
            for i in S:
                if i+1 in rem:mask &= H[:,i]!=H[:,i+1]
            h=H[:,S]
            a=id4[85000+m[h].sum(axis=1)]
            k=np.flatnonzero(mask&(a>=0))
            if not len(k):continue
            A=a[k]
            P=h[k]
            C=np.column_stack((H[k][:,rem],A))
            p=pos(tab,C)
            fired=(C==A[:,None]).sum(axis=1)
            birth=np.ones(len(k),np.int64)
            if d==2:
                mat=np.array(V,'i8')[P]
                b=-206-90*np.sum(mat[:,0,:]*mat[:,1,:],axis=1)
                b*=6*(1+(P[:,0]!=P[:,1]).astype('i8'))
            else:
                for i in (1,2):
                    birth*=np.sum(P[:,:i+1]==P[:,i,None],axis=1)
                b=-3000//birth
            ratio=b*fired*st[p]
            factors[k]+=ratio[:,None].astype(object)*Z[p]
            charge[k]+=np.abs(ratio)
            count+=len(k)
    trunc=np.sign(factors)*(np.abs(factors)//(1<<23))
    if words is not None:
        r['f2']=charge
        r['f1']=trunc
        assert sha256(r.tobytes()).hexdigest()==info['sha']
        if path.exists():assert path.read_bytes()==r.tobytes()
        else:
            with path.open('xb')as f:f.write(r.tobytes())
    assert np.array_equal(charge,r['f2'])
    assert np.array_equal(trunc,r['f1'])
    assert np.max(np.abs(factors))<1<<83
    output=dict(rows=len(H),paths=count,largest_error=int(charge.max()),largest_before_shift=int(np.abs(factors).max()),
                selected_oriented=int(o.sum()),max_power=int(powers.max()),all_match=True)
    print(n,output,flush=True)
    return output
if __name__=='__main__':
    root=Path(sys.argv[1])
    H,names,X=inputs(root)
    tab,st=hashes(H)
    if sys.argv[2]=='--lift':
        sys.path.insert(0,str(base.parent/'density_hist_extend'))
        from incoming import wordlist
        words=wordlist(Path(sys.argv[3]))
        for n in (7,8):save('high'+str(n),high(root,tab,st,X,n,words))
    else:
        for n in map(int,sys.argv[2:]):save('high'+str(n),high(root,tab,st,X,n))
