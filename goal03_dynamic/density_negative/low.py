"""Retain the negative spectral part of the source in the constrained inverse."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'density_project'))
from cross import *
import numpy as np
def low(ov,space):
    link=read('density_project/cross')
    mixed=link['dot'][:]
    labels=[1487+4500*sum(j*j for j in a)for a in __import__('itertools').product(range(-3,4),repeat=3)
            if sum(j*j for j in a)<=9]
    hist=Counter()
    count=hits=0
    for j in range(128):
        s=(space/('p'+str(j))).read_bytes()
        assert len(s)%32==0
        index=np.nonzero(np.frombuffer(s,dtype='<i8')[2::4]>0)[0]
        m={}
        for i in index:
            key,k,v=basis.unpack_from(s,int(i)*32)
            assert k>0
            if not key[0] and not key[1]:continue
            m.setdefault(key,[]).append((k-1,v))
        for key,raw,n in rows.iter_unpack((ov/('d'+str(j))).read_bytes()):
            if key not in m:continue
            z=int.from_bytes(raw,'little',signed=True)
            rate=1487*key[0]+sum(labels[a-1] for a in key[1:] if a)
            assert 0<rate<R0
            den=R0-rate
            x=isqrt(500*(z*(W//P))**2//den)
            hist[rate]+=z*z
            for k,v in m[key]:
                mixed[k]-=(x if z>=0 else -x)*v
                hits+=1
            count+=1
        if j%32==31:print(j+1,count,hits,file=sys.stderr,flush=True)
    assert hist=={a:v for a,n,v in link['histogram'] if a<R0}
    assert count==sum(n for a,n,v in link['histogram'] if a<R0)
    return dict(low=count,hits=hits,dot=mixed)
if __name__=='__main__':print(json.dumps(low(*map(Path,sys.argv[1:])),separators=(',',':')))
