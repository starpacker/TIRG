"""Compare native grouped Grams with a full ordered-slot rational contraction."""
import refine as m
from itertools import permutations,combinations_with_replacement,product
from collections import Counter,defaultdict
from math import factorial as fac
from fractions import Fraction as F
import numpy as np
def independent(d,r,H,V):
    links=defaultdict(dict)
    for h,v in zip(H,V):
        hs=sorted(set(permutations(tuple(map(int,h)))))
        for w in hs:
            links[w[r:]][w[:r]]=F(int(v),len(hs)*m.M.ff)
    gram=Counter()
    for m0 in links.values():
        for (a,x),(b,y) in product(m0.items(),repeat=2):
            gram[a,b]+=x*y
    def mom(w):
        return sum(1024*i+32*j+k for i,j,k in (m.M.K[x]for x in w))
    res=Counter()
    for (a,b),x in gram.items():
        assert mom(a)==mom(b)
        res[mom(a)]+=x*x
    return dict(res)
def run():
    ix=[j for j,(x,y,z) in enumerate(m.M.K)if x*x+y*y+z*z<=1]
    with m.tool()as api, m.tool('purity.c')as compare:
        for d in range(4,7):
            words=[h for h in combinations_with_replacement(ix,d)
                   if all(sum(m.M.K[i][j]for i in h)==0 for j in range(3))]
            H=np.array(words,dtype=np.uint8)
            V=np.array([1+sum((i-61)**2 for i in h) for h in words],dtype=np.int64)
            B,_,_=m.M.masses(d,H,V,V)
            for r in range(2,d//2+1):
                expect=independent(d,r,H,V)
                actual=m.native(api,d,r,H,V)
                upper=m.native(compare,d,r,H,V)
                assert actual==expect
                assert all(y<=B[r][x]**2 and y<=upper[x]for x,y in actual.items())
                print('d,r,words,blocks',d,r,len(H),len(actual),flush=True)
    for a,b,c,d,e,f in product(range(7),repeat=6):
        p,q,u,v=a+b+c,a+d+e,b+d+f,c+e+f
        if max(p,q,u,v)>6:continue
        assert (p-a-b,(p+q+u+v)//2-p-v+c,q-a-d,u-b-d)==(c,d,e,f)
if __name__=='__main__':run()
