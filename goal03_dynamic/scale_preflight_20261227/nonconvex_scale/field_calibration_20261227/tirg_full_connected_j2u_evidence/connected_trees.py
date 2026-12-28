"""Source-only causal Wick graph enumeration for stationary Gaussian connected response.
No physical simulation. Ordered response trees, Wick-normal-order removes terminal self contractions.
"""
from functools import lru_cache
from itertools import product,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
import argparse,json,time

@lru_cache(None)
def comps(n,k):
 if k==1:return ((n,),)
 return tuple((i,)+r for i in range(n+1) for r in comps(n-i,k-1))
@lru_cache(None)
def trees(j,u):
 if j==0 and u==0:return (None,)
 out=[]
 for typ,k,j0,u0 in [('J',2,j-1,u),('U',3,j,u-1)]:
  if j0<0 or u0<0:continue
  for js in comps(j0,k):
   for us in comps(u0,k):
    for subs in product(*(trees(js[i],us[i]) for i in range(k))):out.append((typ,subs))
 return tuple(out)
@lru_cache(None)
def pairings(n):
 if n==0:return ((),)
 out=[]
 for j in range(1,n):
  ids=[i for i in range(1,n) if i!=j]
  for sub in pairings(n-2):out.append(((0,j),)+tuple((ids[a],ids[b]) for a,b in sub))
 return tuple(out)
def canon(resp,cov,j):
 # J internal node indices 4..4+j-1, U next. Canonicalize J swaps.
 def cv(sw):
  m={i:i for i in range(4+j+1)}
  m.update({4+i:4+sw[i] for i in range(j)})
  return tuple(sorted((m[a],m[b]) for a,b in resp)),tuple(sorted(tuple(sorted((m[a],m[b]))) for a,b in cov))
 return min(cv(s) for s in permutations(range(j)))
def connected(n,edges):
 near=[[]for _ in range(n)]
 for a,b in edges:near[a].append(b);near[b].append(a)
 seen={0};todo=[0]
 while todo:
  a=todo.pop()
  for b in near[a]:
   if b not in seen:seen.add(b);todo.append(b)
 return len(seen)==n

def graphs(nj,nu):
 n=4+nj+nu;cnt=Counter();forests=0;wick=0;dropped_self=0;dropped_disconnected=0
 for js in comps(nj,4):
  for us in comps(nu,4):
   for forest in product(*(trees(js[i],us[i])for i in range(4))):
    forests+=1;resp=[];leaves=[];nextj=4;nextu=4+nj
    def visit(tree,parent):
     nonlocal nextj,nextu
     if tree is None:leaves.append(parent);return
     typ,children=tree
     if typ=='J':node=nextj;nextj+=1
     else:node=nextu;nextu+=1
     resp.append((node,parent))
     for c in children:visit(c,node)
    for i,t in enumerate(forest):visit(t,i)
    for pairs in pairings(len(leaves)):
     wick+=1;cov=[(leaves[a],leaves[b])for a,b in pairs]
     if any(a==b for a,b in cov):dropped_self+=1;continue
     if not connected(n,resp+cov):dropped_disconnected+=1;continue
     key=canon(resp,cov,nj);cnt[key]+=1
 return cnt,dict(forests=forests,wick=wick,self_dropped=dropped_self,disconnected_dropped=dropped_disconnected,connected=sum(cnt.values()),canonical=len(cnt))

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--nj',type=int,default=2);p.add_argument('--nu',type=int,default=1);a=p.parse_args();g,info=graphs(a.nj,a.nu);print(info)
