"""Separate RMS for H(.9) and TV to the original K, no state trajectories."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import json,sys
here=Path(__file__).resolve().parent
root=here.parents[1]
@lru_cache(None)
def prices():
    h=(here/'prefix.tsv').read_text(encoding='ascii').splitlines()
    d={}
    for row in h[1:]:
        n,l,t,*_=row.split()
        d[int(n)]=(F(int(l),10**12),F(int(t),10**18))
    assert sorted(d)==list(range(48,65))
    return d
def bound(n):
    return prices()[int(n)]
def compute():
    sys.path[:0]=[str(root),str(root/'goal03r3/timeblock'),str(root/'goal03r4_next/a_lower/layer')]
    import window,transfer,numpy as np
    from mpmath import iv
    from mpmath.libmp import to_rational
    from math import ceil
    sys.path.insert(0,str(root/'goal03r3/weakdual/spectrum'))
    import thermal as th
    assert Path(th.__file__).resolve()==root/'goal03r3/weakdual/spectrum/thermal.py'
    th.clock.probability=transfer.force.probability
    iv.dps=44
    R=iv.mpf
    rr=window.rr
    def up(v,d):return ceil(F(*to_rational(v._mpi_[1]))*10**d)
    data=json.loads((root/'goal03r3/thermal.txt').read_text(encoding='utf-8').splitlines()[-1])
    f=window.primary(data['forms'])
    E=f.charge((F(497,10**9),F(958,10**9)))
    a={k:th.cap(k) for k in range(38,91)}
    A=np.array([float(a[k].b) for k in a])
    b={}
    for i in range(1,64):
        v=R(0)
        b[i,90]=v
        for k in range(89,37,-1):
            v+=(a[k+1]-a[k])*th.price(i,k)
            b[i,k]=v.b
    B=np.array([[float(b[i,k]) for k in a] for i in range(1,64)])
    answer={}
    for t in [F(0)]+[F(v,32) for v in range(1,33)]:
        e=sum(window.hull(E,t,q) for q in range(2))
        price=e
        d=R(1);cuts=[]
        for i in range(1,64 if t else 48):
            w=F(1) if i<48 else t
            y=float(d.b)*A
            index=int(np.argmin((y+1/float(w))*(float(price.b)+B[i-1]/y)))
            k=index+38
            cuts.append(k)
            price+=b[i,k]/(d*a[k])
            d=a[k]*d+rr(1/w)
            if i+1>=48:
                l=up(iv.sqrt(price*d),12)
                row=(l,t,up(e,18),up(price-e,18),tuple(cuts))
                answer[i+1]=min(answer.get(i+1,(10**12,)),row)
    qr=[transfer.z(k) for k in range(90,301)]
    weights=[(iv.sqrt(R(k+1))-iv.sqrt(R(k)))/(80*iv.sqrt(iv.pi)) for k in range(90,300)]+[R(1)]
    # Group four steps at the highest variance in each group, as in transfer.py.
    levels=[R(0)]
    for j in range(3,64,4):
        v=iv.sqrt(R(90)*j/3200)
        assert qr[0]>v
        u=sum(p*(transfer.c.mills(z-v,8)+transfer.c.mills(z+v,8)) for p,z in zip(weights,qr))
        for _ in range(4):levels.append(levels[-1]+u)
    rows=['n\tL2_times_1e12\tTV_times_1e18\tpost_weight\tenergy_times_1e18\ttail_times_1e18\tcut_indices']
    for i in range(48,65):
        l,t,e,b,ks=answer[i]
        v=up(levels[i],18)
        rows.append('\t'.join(map(str,(i,l,v,t,e,b,','.join(map(str,ks))))))
        print(i,l/1e12,v/1e18,t,flush=True)
    return ('\n'.join(rows)+'\n').encode()
if __name__=='__main__':
    assert __debug__
    data=compute()
    p=here/'prefix.tsv'
    if sys.argv[1:]==['--save']:p.write_bytes(data)
    else:assert p.read_bytes().replace(b'\r\n',b'\n')==data
