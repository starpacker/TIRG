"""Read-only independent full archive check. Supply the directory with the transient files."""
from pathlib import Path
import sys,struct,gzip,json,hashlib
from math import factorial,prod,comb
from collections import Counter,defaultdict
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_middle_check'))
from independent import modes,num,swap,plus,Q,zero,F,up,root
from receipt7 import compare
base=here.parent/'density_seven'
middle=here.parent/'density_middle'
fields=np.asarray(modes)
k2=(fields**2).sum(axis=1)
trans=np.array([np.frombuffer(s,dtype=np.uint8)[:123]for s in swap])
def check_source(work):
    splits=Counter(plus(a,b)for a in modes for b in modes if a<=b)
    N=np.array([splits[u]for u in modes])
    P=np.array([[splits[plus(i,j)] for i in modes]for j in modes])
    V=np.array([[int(plus(i,j) in Q)for i in modes]for j in modes])
    totals={}
    for n,dx in zip((6,7,8,6),json.loads((middle/'sources.json').read_bytes())+[None],strict=True):
        if dx:
            data=(work/f'source{n}').read_bytes()
            assert hashlib.sha256(data).hexdigest()==dx['sha256']
        else:
            data=gzip.decompress((here.parent/'density_self'/'trial.gz').read_bytes())
        H=np.frombuffer(data,np.uint8).reshape(-1,24)[:,:n]
        assert np.max(H)<123
        count=0
        for start in range(0,len(H),40000):
            A=H[start:start+40000]
            assert not fields[A].sum(axis=1).any()
            if n==6:count+=N[A].sum()
            else:
                count+=len(A)if n==7 else np.count_nonzero(A==61)
                X=P if n==7 else V
                for i in range(n):
                    for j in range(i):count+=X[A[:,i],A[:,j]].sum()
        totals[str(n) if dx else 'trial']=int(count)
    return totals
def price(work):
    y=json.loads((base/'checked.json').read_bytes())
    digest=hashlib.sha256()
    seen=Counter();W=Counter()
    hits=mx=0
    coeff=struct.Struct('<8x16sQQ')
    slots=np.empty(y['terms'],np.uint64)
    lookup=np.array([[comb(j+i,i+1)for j in range(123)]for i in range(7)],np.uint64)
    cursor=0
    with (work/'out7').open('rb')as f:
        while raw:=f.read(8192*40):
            digest.update(raw)
            H=np.frombuffer(raw,np.uint8).reshape(-1,40)[:,:7]
            assert not fields[H].sum(axis=1).any()
            assert (np.sort(H)==H).all()
            # Check equality against all 48 signed coordinate maps,
            # using a 7-byte order-preserving word rank for each image.
            pack=lambda A:np.sum(A*128**np.arange(6,-1,-1),axis=-1,dtype=np.int64)
            k=pack(H)
            stab=np.zeros(len(k),np.int64)
            for g in trans:
                v=pack(np.sort(g[H],axis=1))
                assert np.all(v>=k)
                stab+=v==k
            assert np.all(stab>0)and not np.any(48%stab)
            for i in range(1,7):stab*=1+np.sum(H[:,:i]==H[:,[i]],axis=1)
            slots[cursor:cursor+len(H)]=sum(lookup[i,H[:,i]]for i in range(7))
            cursor+=len(H)
            spectra=np.sort(k2[H],axis=1)@(10**np.arange(7))
            index=np.count_nonzero(H==61,axis=1)
            seen.update(index.tolist())
            for (a,e,b),d,k in zip(coeff.iter_unpack(raw),stab.tolist(),spectra.tolist(),strict=True):
                v=abs(int.from_bytes(a,'little',signed=True))+e
                W[k]+=d*v*v
                hits+=b
                mx=max(e,mx)
    assert digest.hexdigest()==y['sha256']
    assert cursor==len(slots)==len(np.unique(slots))
    assert hits==y['updates']and mx==y['max_radius']
    A=F();B=defaultdict(F)
    for k,v in W.items():
        H=[1487+4500*int(a)for a in str(k).zfill(7)]
        t=F(500**7*v,48*10**36*prod(H))
        A+=t
        B[H.count(1487)]+=500*t/sum(H)
    def check(x,t):
        v=F(x)
        assert (v-F('1e-21'))**2<t<=v*v
    check(y['rms'],A);check(y['negative'],sum(B.values()))
    assert len(seen)==len(y['by_zero'])
    for j,v in B.items():
        n,r=y['by_zero'][str(j)]
        assert n==seen[j]
        check(r,v)
    return dict(ordered_rows=cursor,spectra=len(W),updates=hits,max_radius=mx,
            rms=up(root(A)),negative=up(root(sum(B.values()))),digest=y['sha256'])
if __name__=='__main__':
    work=Path(sys.argv[1])
    a=check_source(work)
    print(a,flush=True)
    b=price(work)
    assert sum(a.values())==b['updates']
    compare(dict(updates=a,archive=b),'archive.json')
