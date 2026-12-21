"""Independently count all preimages by degree and rate; check contractions on a star."""
from source8 import *
from collections import defaultdict
from itertools import combinations
sys.path.insert(0,str(base.parent/'density_hist_six'))
from verify import star,canon
def direct(data):
    a=[(bytes(h),int(x),int(e))for H,X,E in data for h,x,e in zip(H,X,E)]
    v=Counter();b=Counter();l=Counter()
    for (h,x,e),(g,y,u)in product(a,repeat=2):
        for r in range(min(len(h),len(g))+1):
            if len(h)+len(g)-2*r<7:continue
            for s in set(combinations(h,r)):
                t=bytes(s)
                h0=h;g0=g;m=1
                for i,n in Counter(t).items():
                    m*=math.comb(h.count(i),n)*math.comb(g.count(122-i),n)*math.factorial(n)
                    h0=h0.replace(bytes([i]),b'',n)
                    g0=g0.replace(bytes([122-i]),b'',n)
                if m:
                    z=canon(h0+g0)
                    v[z]+=m*x*y
                    b[z]+=m*(abs(x)*u+abs(y)*e+e*u)
                    l[z]+=m*max(0,abs(x)-e)*max(0,abs(y)-u)
    return v,b,l
def count():
    # For ∑ k² ≤13, every resulting coordinate lies between -13 and +13.
    # One update per Fourier mode, in increasing degree to allow repetitions.
    d=[[Counter()for i in range(14)]for j in range(13)]
    d[0][0][0]=1
    for z,q in zip(M.K,Q):
        step=z[0]+32*z[1]+1024*z[2]
        for n in range(12):
            for j in range(14-q):
                if 1487*(n+1)+4500*(j+q)>=72000:continue
                y=d[n+1][j+q]
                for p,k in d[n][j].items():y[p+step]+=k
    return { (n,j):d[n][j][0]for n in range(7,13)for j in range(14)if d[n][j][0] }
def run():
    d=count()
    first=None
    for cam in 'AB':
        for tag,rows in json.loads((base/(cam+'.json')).read_bytes()).items():
            x=Counter()
            keys=set()
            for hh,o,_,e,l in rows:
                h=bytes.fromhex(hh)
                w=orbit(h)
                assert min(w)==h and len(w)==o and h not in keys and min(e,l)>=0
                assert not any(map(sum,zip(*(M.K[j]for j in h))))
                x[len(h),power(h)]+=o
                keys.add(h)
            assert dict(x)==d
            if first is None:first=keys
            else:assert first==keys
            test7(cam,tag,masses(rows)[0])
    with module()as mod:
        data=[star(3,j)for j in (1,-1)]
        tables=[direct(z)for z in data]
        h=sorted(set.union(*(set(v)for v,b,c in tables)))
        proposed=parse(h,solve(mod,h,data))
        for tab,rows in zip(tables,proposed.values()):
            for w,o,*vals in rows:
                assert vals==[z[bytes.fromhex(w)]for z in tab]
    print(len(first),'orbits,',sum(d.values()),'words,',len(h),'star outputs per sign')
if __name__=='__main__':run()
