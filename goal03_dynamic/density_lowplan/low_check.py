"""Independent low-row check of the diagnostic used for spectral post-processing."""
from coverage_src import *
from collections import defaultdict
from math import isqrt,factorial,ceil
import struct,zlib
import numpy as np
def reconstruct(old):
    data,trial=inputs()
    proposed=s.read('density_lowplan/trial')
    assert [h.hex() for h in trial]==[h for h,x in proposed]
    X=[int(x)for h,x in proposed]
    result=defaultdict(int)
    numer=defaultdict(int)
    terms=Counter()
    source={}
    U,P=s.U,s.P
    oldwidth=s.read('density_overlap/checked')['source']['source_width']
    extra=1000*max(b-a for a,b in data.values())
    eps=len(X)+1+ceil(F(sum(abs(x)for x in X)+U*(oldwidth+extra),P))
    fmt=struct.Struct('=14sH16s')
    for j in range(256):
        raw=np.fromfile(old/str(j),dtype='u1').reshape(-1,32)
        # A run of trailing ff padding starts at or before byte 5.
        for h,i,y in fmt.iter_unpack(raw[raw[:,5]==255].tobytes()):
            H=h.rstrip(b'\xff')
            b=int.from_bytes(y,'little',signed=True)
            assert len(H)<=5 and zlib.crc32(H)%256==j
            if i==len(X):
                assert H not in source
                source[H]=b
            else:
                t=X[i]*b+min(X[i],0)
                result[H]+=t//P
                numer[H]+=t
                terms[H]+=1
    for H in source.keys()|data.keys():
        t=U*(source.get(H,0)+1000*data.get(H,(0,0))[0])
        result[H]+=t//P
        numer[H]+=t
        terms[H]+=1
    assert len(result)==11593 and set(h for h in result if len(h)>=2)==data.keys()
    assert all(0<=numer[h]-P*z<terms[h]*P for h,z in result.items())
    return result,eps,terms
def verify(old,scratch):
    raw,e,terms=reconstruct(old)
    ref=s.read('density_lowplan/checked')
    assert e==ref['error_units']
    mean=raw.pop(b'')
    assert F(ref['center'][0])<=F(mean,s.U)<=F(mean+e,s.U)<=F(ref['center'][1])
    counts=Counter()
    rel=Counter()
    grid=10**36
    fmt=struct.Struct('=16s16sH')
    for j in range(128):
        allrows=(scratch/('d'+str(j))).read_bytes()
        x=np.frombuffer(allrows,'u1').reshape(-1,34)
        for h,v,n in fmt.iter_unpack(x[(x[:,32]<=5)&(x[:,33]==0)].tobytes()):
            h0=h[1:].rstrip(b'\0')
            u=bytes(a-1 for a in h0)
            assert zlib.crc32(u)%128==j and c.Z not in u
            H=bytes(sorted(u+bytes([c.Z])*h[0]))
            assert len(H)==n
            z=raw.pop(H)
            size=len({bytes(sorted(H.translate(g))) for g in c.trans})
            y=(abs(z)+e)**2*prod(factorial(a)for a in Counter(H).values())*500**n
            t=s.U**2*size*prod(c.q[a]for a in H)
            v0=int.from_bytes(v,'little',signed=True)
            assert (isqrt(grid*y//t)*(-1 if z<0 else 1))==v0
            counts[n]+=1
            rel[n]+=ceil(F(y*500*10**40,t*c.rate(H)))
    assert not raw
    assert {str(k):v for k,v in counts.items()}=={k:v for k,v in ref['orbits'].items() if int(k)<=5}
    assert all(abs(F(v,10**40)-F(ref['negative_squared'][str(k)]))<F('2e-21')for k,v in rel.items())
    return dict(low_degree_signed_values=sum(counts.values()),by_rank=dict(sorted(counts.items())),
        terms=sum(terms.values()),max_terms=max(terms.values()),error_units=e,all_signed_integers_match=True)
if __name__=='__main__':print(json.dumps(verify(*map(Path,sys.argv[1:3])),indent=1))
