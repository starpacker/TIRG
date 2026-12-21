"""Independent integer regression on signed plane and axial kernels."""
from sign2 import *
from itertools import combinations
import runpy
from collections import Counter,defaultdict
case=runpy.run_path(str(here0/'audit.py'))
star=case['star']
orient=case['orient']
split=case['split']
parity=case['labels']
@cache
def test(d):
    H,V=star(d)
    w=V.astype(np.int32)
    if d<6:
        for i,h in enumerate(H):
            z=min(orient(h,t)for t in range(4))
            if sum((i+1)*k for i,k in enumerate(z))%5<=1:w[i]*=-1
    return H,w
def direct(d,e):
    rows=defaultdict(Counter)
    for h,x in zip(*test(d)):
        for a,t in split(tuple(map(int,h)),2):
            rows[t][a]+=int(x)
    out=defaultdict(Counter)
    for t,k in rows.items():
        for a,b in product(k,repeat=2):
            m=M.fact(t)*k[a]*k[b]
            for u,_ in split(t,e):
                out[a,b][parity(u),int(m<0)]+=abs(m)
    return out
def audit():
    values={k:direct(*k)for k in cols[2]}
    hits=0
    with sign2()as api:
        for d in range(2,7):
            h,w=test(d)
            a=np.abs(w).astype(np.uint32)
            p=np.maximum(w,0).astype(np.uint32)
            n=np.maximum(-w,0).astype(np.uint32)
            api.low2(d,len(h),h.ctypes.data,a.ctypes.data,p.ctypes.data,n.ctypes.data)
        for g in sorted(set(orientations().values())):
            buf=integers(difference(api,g))
            for i,(d,e)in enumerate(cols[2]):
                for j,(a,b)in enumerate(cols[2]):
                    R=np.zeros((8,8,8),object)
                    for (x,y),q in values[d,e].items():
                        z=values[a,b].get((orient(x,g),orient(y,g)))
                        if not z:continue
                        m=M.fact(x)*M.fact(y)
                        for (u,k),(v,p)in product(q,z):
                            if k==p:continue
                            R[parity(x),u,permute(inverse(g),v)]+=q[u,k]*z[v,p]*m
                    assert np.array_equal(R,buf[i,j]),(d,e,a,b,g)
                    hits+=np.count_nonzero(R)
    print('opposite-sign grids',len(cols[2])**2*len(set(orientations().values())),'nonzero entries',hits)
if __name__=='__main__':audit()
