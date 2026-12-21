"""Independent checks on closure, repeated calls, integer contractions and lifted columns."""
from control6 import *
from itertools import combinations,combinations_with_replacement
from collections import Counter
from low import fac
from math import comb
maps=[bytes.maketrans(bytes(range(123)),bytes(
        M.idx[tuple(s[j]*k[p[j]]for j in range(3))]for k in M.K))
      for p in permutations(range(3))for s in product((-1,1),repeat=3)]
def images(h):
    return {bytes(sorted(h.translate(t)))for t in maps}
def canon(h):
    return min(images(h))
def camera_min(h):
    return min(bytes(sorted(h.translate(maps[i])))for i in (0,1,6,7))
def total(h):
    return tuple(sum(M.K[i][k]for i in h)for k in range(3))
def direct(data):
    allz=[(bytes(h),int(x),int(e)) for H,X,E in data for h,x,e in zip(H,X,E)]
    result=Counter();radii=Counter()
    for (h,x,t),(g,y,u)in product(allz,repeat=2):
        r=len(h)+len(g)-6
        if r<0 or r%2:continue
        r//=2
        for sub in set(combinations(h,r)):
            T=bytes(sub)
            A=bytes(h);B=bytes(g);m=1
            for j,l in Counter(T).items():
                neg=122-j
                if g.count(neg)<l:
                    m=0;break
                m*=comb(h.count(j),l)*comb(g.count(neg),l)*fac(l)
                A=A.replace(bytes([j]),b'',l)
                B=B.replace(bytes([neg]),b'',l)
            if m:
                z=canon(A+B)
                result[z]+=m*x*y
                radii[z]+=m*(abs(x)*u+abs(y)*t+t*u)
    return result,radii
def star(test,sign):
    ids=[i for i,q in enumerate(Q)if q<=5987]
    data=[]
    for d in range(7):
        hs=[h for h in combinations_with_replacement(ids,d)if total(h)==(0,0,0)]
        def value(h):
            a=camera_min(bytes(h))
            return (test*123+sum((j+1)*i for j,i in enumerate(a)))%53-26+sign*(len(h)<6)
        data.append((np.array(hs,dtype=np.uint8),np.array([value(h)for h in hs],np.int32),
                     np.array([(value(h)+66)%9 for h in hs],np.int32)))
    return data
def verify_small():
    with module()as lib:
        labels,count,group=setup(lib)
        a,b=stored()
        assert np.array_equal(a,labels) and np.array_equal(b,count)
        for k in (1,2):
            trial=[star(k,s)for s in (1,-1)]
            val=solve(lib,len(count),trial)
            for i,data in enumerate(trial):
                x,e=direct(data)
                for j,h in enumerate(labels):
                    assert pair(val[i,j].tobytes())==(x[bytes(h)],e[bytes(h)])
                print('star',k,i,len(x))
def check_lift():
    keys=lbase()[0][1:848]
    index={h:i for i,h in enumerate(keys)}
    G=gen6(keys).tocsr()
    labels,count=stored()
    seen=set()
    for i,w in enumerate(labels):
        h=bytes(w)
        flag=h.count(61),max(map(h.count,h))
        if flag in seen and i%179:continue
        seen.add(flag)
        assert min(images(h))==h and len(images(h))==count[i]
        v=Counter()
        for t in set(combinations(h,3)):
            q=total(t)
            if q not in M.idx:continue
            source=h
            for z in t:source=source.replace(bytes([z]),b'',1)
            a=M.idx[q]
            source+=bytes([a])
            images0=images(source)
            j=index[min(images0)]
            v[j]+=F(int(count[i])*source.count(a)*6,len(images0)*M.fact(t))
        row=G[i]
        assert dict(zip(row.indices,row.data))==dict(v)
    print('lift classes',len(seen),'rows',len(labels))
if __name__=='__main__':
    verify_small()
    check_lift()
