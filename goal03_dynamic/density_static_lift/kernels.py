"""Signed first hidden lift. Single complex output per shell."""
from pathlib import Path
import sys
here_l=Path(__file__).resolve().parent
sys.path[:0]=[str(here_l.parent/d)for d in ('density_hidden_stein','density_hodge_second')]
import forms as fh
from flow import *
from math import comb
from itertools import combinations

def projected():
    targets=set(view('A')+view('B'))
    out={i:Counter()for i in targets}
    z={fh.index[neg(i)]:i for i in targets}
    for W,size in fh.reps():
        n=len(W)-1
        if not n or not set(K[i]for i in W)&{9,18,45}:continue
        r=fh.slots(W)[0]
        if not r:continue
        g=fh.images(bytes(fh.index[i]for i in W))
        assert len(g)==size
        for h in g:
            for i in set(h)&z.keys():
                T=tuple(fh.vectors[j]for j in h.replace(bytes([i]),b'',1))
                b=fac(n)//prod(fac(v)for v in Counter(T).values())
                out[z[i]][T]=r*b
    return out

def pilot(P,k,cam,w):
    visible={i for j in view(cam)for i in (j,neg(j))}
    m,f=stencil(k,visible,w)
    z,c=contraction(k,m,F())
    c-=P[k][k,]
    for T,r in P[k].items():
        if len(T)>1:z[T]-=r
    B=bins(z,k)
    u=sum(fac(d)*sum(a[0].values()) for d,a in B.items())
    v=p.walk(B)
    mu2=u+sigma*sq(v-u*u)
    return float(u)**.5,float(mu2)**.5,[float(fac(d)*sum(r[0].values()))**.5 for d,r in B.items()],float(c)
if __name__=='__main__':
    P=projected()
    for w in (F(1),F(1,2),F()):
        for cam in 'AB':
            Z=[pilot(P,k,cam,w)for k in view(cam)]
            print(cam,w,(2*sum(t[1]**2 for t in Z))**.5,Z,flush=True)
