"""Group source amplitudes in exact integer occupation bins, in streaming mode."""
from pathlib import Path
from collections import Counter
from itertools import product,permutations
from math import prod,comb,factorial,isqrt
from fractions import Fraction as F
import numpy as np
import sys,hashlib,struct,json,gzip
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_middle_check'))
from independent import modes,num,swap,plus,Q,zero,opp,action
C=np.array(modes,dtype=np.int64)
K=np.sum(C**2,axis=1)
G=np.array([list(g[:123])for g in swap])
axes=[num[(1,0,0)],num[(0,1,0)],num[(0,0,1)]]
transforms=[]
for g in G:
    R=C[g[axes]]
    transforms.append((g,np.argmax(abs(R),axis=0),np.sum(R,axis=0)))
shell=lambda x:tuple(sorted(map(abs,x)))
classes=tuple(sorted(set(map(shell,modes))))
classid=np.array([classes.index(shell(x))for x in modes])
qr=tuple(int(Q[x]*500)for x in classes)
assert len(classes)==10
def norms(H):
    M=np.einsum('nki,nkj->nij',C[H],C[H])
    stab=np.zeros(len(H),np.int64)
    for g,p,r in transforms:
        eligible=np.ones(len(H),bool)
        for i in range(3):
            for j in range(i,3):
                if p[i]==i and p[j]==j and r[i]==r[j]:continue
                eligible&=M[:,i,j]==M[:,p[i],p[j]]*(r[i]*r[j])
        u=np.flatnonzero(eligible)
        Y=H[u]
        stab[u]+=np.all(np.sort(g[Y],axis=1)==Y,axis=1)
    assert np.all(stab>0)and not np.any(48%stab)
    for i in range(1,H.shape[1]):stab*=1+np.sum(H[:,:i]==H[:,[i]],axis=1)
    return stab
def read(name):return json.loads((here.parent/(name+'.json')).read_bytes())
def digest(xs):
    h=hashlib.sha256()
    for x in xs:h.update(x)
    return h.hexdigest()
def collect(work,n,extra=False):
    assert n in (7,8) and (not extra or n==7)
    source=work/f'source{n}'
    if extra:
        small={}
        with source.open('rb')as f:
            while u:=f.read(24*4096):
                for k,b in struct.iter_unpack('<7sx16s',u):
                    small[k]=int.from_bytes(b,'little',signed=True)
        assert len(small)==133944
    group=Counter()
    row=40 if extra else 24
    rec='<7sx16s16x'if extra else '<8s16s'
    sha=hashlib.sha256();aux=hashlib.sha256()
    total=0
    alt=(work/'ans7_7').open('rb')if extra else None
    with (work/'out7'if extra else source).open('rb')as f:
        while raw:=f.read(row*16384):
            sha.update(raw)
            H=np.frombuffer(raw,np.uint8).reshape(-1,row)[:,:n]
            total+=len(H)
            W=norms(H).tolist()
            key=np.sum(1<<(4*classid[H]),axis=1).tolist()
            if extra:
                a=alt.read(len(raw));aux.update(a)
                rates=(4500*K[H]+1487).sum(axis=1).tolist()
                for j,(h,b)in enumerate(struct.iter_unpack(rec,raw)):
                    tx=int.from_bytes(a[40*j:40*j+16],'little',signed=True)
                    x=small.pop(h,0)+tx*500//rates[j]
                    group[key[j]]+=W[j]*(abs(x)+3)**2
            else:
                for j,(h,b)in enumerate(struct.iter_unpack(rec,raw)):
                    x=int.from_bytes(b,'little',signed=True)
                    group[key[j]]+=W[j]*(abs(x)+2)**2
    if extra:
        assert not alt.read(1)and not small
        alt.close()
        assert sha.hexdigest()==read('density_seven/checked')['sha256']
        assert aux.hexdigest()==read('density_pair7/checked')['sha256']
    else:assert sha.hexdigest()==read('density_middle/sources')[n-6]['sha256']
    print('rows',n,extra,total,len(group),flush=True)
    return dict(source_sha256=sha.hexdigest(),trial_sha256=aux.hexdigest() if extra else None,rows=total,
               weights={str(k):v for k,v in sorted(group.items())})
def decode(k):return tuple((int(k)>>(4*j))&15 for j in range(10))
def flatten(z):
    return tuple(i for i,n in enumerate(z)for _ in range(n))
def price(rec):
    k=rec['weights'];coef=F();re=F()
    for w,b in k.items():
        p=flatten(decode(w))
        r=[qr[i]for i in p]
        v=F(b*500**len(r),48*10**36*prod(r))
        coef+=v
        re+=v*sum(r)/500
    return float(coef)**.5,float(re)**.5
def dump(d,name):
    p=here/name
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==d
if __name__=='__main__':
    work=Path(sys.argv[1])
    rec={}
    for n,x in [(7,False),(8,False),(7,True)]:
        row=collect(work,n,x)
        rec['7add'if x else str(n)]=row
        print(price(row),flush=True)
    dump(rec,'atoms.json')
