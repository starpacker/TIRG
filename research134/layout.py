from itertools import product,permutations
from collections import Counter
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def sub(x,y):return tuple(i-j for i,j in zip(x,y))
def neg(x):return tuple(-i for i in x)
def canonical(x,y,u,v):
 a=(x,y,neg(u),neg(v))
 return min(tuple(sorted(min(z,neg(z)) for z in zip(*b))) for b in permutations(a))
def layout():
 K={x for x in product(range(-3,4),repeat=3) if dot(x,x)<=9}
 O=Counter(tuple(sorted(map(abs,sub(x,neg(y))))) for x in K for y in K)
 keys={};meta=[];dims=[];const=Counter()
 for d in sorted(O):
  p=[(x,sub(d,x)) for x in sorted(K) if sub(d,x) in K and x<=sub(d,x)]
  unit=O[d]//sum(1+(x!=y) for x,y in p)
  p=[(x,y) for x,y in p if dot(x,x)+dot(y,y)>0]
  dims.append(len(p))
  for x,y in p:
   for u,v in p:
    a=canonical(x,y,u,v)
    key=keys.setdefault(a,len(keys))
    m=(1+(x!=y))*(1+(u!=v))
    f=dot(x,y)*dot(u,v)*(dot(d,d)<=9)
    r=dot(d,d)
    w=(dot(x,x)+dot(y,y))*(dot(u,u)+dot(v,v))
    meta.append((key,m,unit,f,r,w))
 return np.array(meta),dims
if __name__=='__main__':
 data,dims=layout()
 print(len(data),max(data[:,0]),dims)
 np.savez(here/'index.npz',data=data,dims=dims)
