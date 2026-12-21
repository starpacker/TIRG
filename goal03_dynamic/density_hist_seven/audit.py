"""Check the full seven-index activation on a sparse invariant camera star."""
from solve7 import *
sys.path.insert(0,str(base.parent/'density_hist_six'))
from verify import star,canon,images
from collections import Counter
from itertools import combinations
from math import comb,factorial as fac
def direct(data):
    a=[(bytes(h),int(x),int(e))for H,X,E in data for h,x,e in zip(H,X,E)]
    v=Counter();b=Counter()
    for (h,x,e),(g,y,u)in product(a,repeat=2):
        d=len(h)+len(g)-7
        if d<0 or d%2:continue
        for s in set(combinations(h,d//2)):
            t=bytes(s)
            h0=h;g0=g;m=1
            for i,n in Counter(t).items():
                m*=comb(h.count(i),n)*comb(g.count(122-i),n)*fac(n)
                h0=h0.replace(bytes([i]),b'',n)
                g0=g0.replace(bytes([122-i]),b'',n)
            if m:
                z=canon(h0+g0)
                v[z]+=m*x*y
                b[z]+=m*(abs(x)*u+abs(y)*e+e*u)
    return v,b
def audit(lib,n):
    data=[star(5,j)for j in (1,-1)]
    terms=[direct(z)for z in data]
    labels,c,raw,w=solve7(lib,n,data)
    result={}
    for index,(v,e) in enumerate(terms):
        assert np.count_nonzero(raw[index].any(axis=1))==sum(bool(v[k]or e[k])for k in v)
        y=Counter()
        for key in v:
            chosen=np.flatnonzero(np.all(labels==np.frombuffer(key,np.uint8),axis=1))
            assert len(chosen)==1
            i=int(chosen[0])
            assert len(images(key))==int(c[i])
            x=raw[index,i].tobytes()
            assert int.from_bytes(x[:16],'little',signed=True)==v[key]
            assert int.from_bytes(x[16:],'little')==e[key]
            q=sum(sum(a*a for a in M.K[j])for j in key)
            y[q]+=(abs(v[key])+e[key])**2*M.fact(key)*(48//int(c[i]))
        assert all(y[k]==int.from_bytes(w[index,k].tobytes(),'little')for k in range(64))
        result[str(index)]=dict(rows=len(v),n=sum(y.values()))
    assert int(c.sum())==112032328
    assert all(c>0)and not np.any(48%c)
    for h,m in zip(labels[::5000],c[::5000]):
        z=bytes(h)
        assert canon(z)==z and len(images(z))==m
    print(result)
if __name__=='__main__':
    with module()as lib:
        n,g=setup(lib)
        audit(lib,n)
        lib.done7()
