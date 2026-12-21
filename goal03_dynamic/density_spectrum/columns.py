"""Exact certificates for the two incoming sources against the low-frequency tests."""
from pathlib import Path
local=Path(__file__).resolve().parent
import sys
sys.path.insert(0,str(local.parent/'density_outer'))
import signed as s
import json,struct,numpy as np
from math import isqrt,prod
from fractions import Fraction as F
from functools import lru_cache
S=72000*10**18
P=s.P
Q=s.Q
k=F('43.27802432937124')/144
ell=1-F('.632310375')-k
alpha=ell/k
@lru_cache(None)
def factor(rate,m):
    d=rate-144*500
    assert d
    x=d+(alpha*rate if d>0 else F())
    c=(P*P*500**(1+m)*abs(d)/(x*x))/S**2
    return c.numerator,c.denominator,(1 if d>0 else -1)
def columns(w,space):
    data=w/'intersect18'
    ref=json.loads((local/'intersect.json').read_bytes())
    from hashlib import sha256
    assert sha256(data.read_bytes()).hexdigest()==ref['sha256']
    vec=[[0]*s.ncol for _ in range(2)]
    size=[0,0]
    checksum=rows=total=0

    hist={}
    with data.open('rb')as file:
        for j in range(128):
            blob=(space/f'p{j}').read_bytes()
            matrix=np.frombuffer(blob,'V16,<i8,<i8')
            checksum+=sum(v*v for v in matrix['f2'].tolist())
            total+=len(matrix)
            u=matrix['f0'].copy().view('u1').reshape(-1,16)
            n=(u[:,1:]!=0).sum(axis=1)+u[:,0]
            rows0=matrix[(n==9)|(n==10)]
            keys,indices=np.unique(rows0['f0'],return_inverse=True)
            assert file.read(keys.nbytes)==keys.tobytes()
            raw=file.read(keys.nbytes*2)
            seen=[];vals=[];signs=[]
            for key,(word,rate,mul,orb,m)in zip(struct.iter_unpack('16s',keys.tobytes()),struct.iter_unpack('<16s4i',raw),strict=True):
                key=key[0]
                z=int.from_bytes(word,'little',signed=True)
                a,b,sg=factor(rate,m)
                val=0
                i=m-9
                if z:
                    den=prod(s.q[l-1] for l in key[1:]if l)*1487**key[0]
                    amp=z*z*mul*orb
                    val=isqrt(a*amp//(b*den))
                    if z*sg<0:val=-val
                    size[i]+=1
                    index=(m,rate)
                    hist[index]=hist.get(index,0)+amp*500**m*10**8//den
                seen.append(i);signs.append(sg);vals.append(val)
            for idx,mark,v in zip(indices.reshape(-1).tolist(),rows0['f1'].tolist(),rows0['f2'].tolist(),strict=True):
                assert mark*signs[idx]<0
                vec[seen[idx]][abs(mark)-1]+=v*vals[idx]
            rows+=len(rows0)
            if j%32==0:print('done',j,size,file=sys.stderr,flush=True)
        assert not file.read(1)
    assert total==s.meta['entries']and checksum==s.meta['norm2']and rows==ref['counts'][0]and sum(size)==ref['counts'][2]
    return dict(alpha=str(alpha),size=size,bins=[[m,r,v]for(m,r),v in sorted(hist.items())],grid=10**8*S*S,
                vectors=vec)
if __name__=='__main__':print(json.dumps(columns(*map(Path,sys.argv[1:3])),separators=(',',':')))
