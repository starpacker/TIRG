"""Sharper fourth moment on one real shell. No field samples."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
def shell_bound():
    waves=[v for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)==5]
    assert len(waves)==24 and all(tuple(-i for i in v)==waves[23-j] for j,v in enumerate(waves))
    def add(a,b,sign=1):return tuple(i+sign*j for i,j in zip(a,b))
    n=Counter(add(x,y) for x in waves for y in waves)
    n[0,0,0]=0
    half=waves[:12]
    M=[[F(n[add(x,y)]+n[add(x,y,-1)],2) for x in half] for y in half]
    assert all(row[i]==F(1,2) and max(row)<=5 and sum(row)==F('40.5') for i,row in enumerate(M))
    B=[[F(2*(i==j)+4)-v for j,v in enumerate(row)] for i,row in enumerate(M)]
    pivots=[]
    while B:
        p=B[0][0]
        assert p>0
        pivots.append(p)
        B=[[v-row[0]*z/p for v,z in zip(row[1:],B[0][1:])] for row in B[1:]]
    # Combine M≤5J−4.5I entrywise with M≤2I on 1-perp.
    assert F(1)+F(4,13)*5+F(9,13)*(F('40.5')-2)/12<F('4.76')
    print('shell fourth bound 4.76, smallest exact elimination pivot',min(pivots))
    return True
if __name__=='__main__':shell_bound()
