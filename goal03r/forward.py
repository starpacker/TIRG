"""Independent forward-only raw moments. No adjoint drift, no Wick generator."""
import itertools as it
from functools import lru_cache
from math import exp
import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.sparse import csr_matrix
K=[p for p in it.product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9]
def minus(p):return tuple(-x for x in p)
a,b,c,d=(1,0,0),(1,1,0),(1,2,0),(-2,-1,0)
u=(a,c);v=(minus(b),)*2
def solve(s,m,h):
 def diag(i):return m+s*sum(x*x for x in i)
 def rate(z):return sum(map(diag,z))
 @lru_cache(None)
 def splits(i):
  out=[]
  for j in K:
   k=tuple(x-y for x,y in zip(i,j))
   if k in K:out.append((j,k,(diag(j)+diag(k)-diag(i)-m)/2))
  return out
 def vertex(z,measure=False):
  for l,i in enumerate(z):
   for j,k,t in splits(i):
    if measure or t:yield tuple(sorted(z[:l]+z[l+1:]+(j,k))),(-.5 if measure else t)
 def lap(z):
  for i,j in it.combinations(range(len(z)),2):
   if z[i]==minus(z[j]):yield z[:i]+z[i+1:j]+z[j+1:]
 def wick(z):
  if not z:return 1.
  return sum(wick(z[1:i]+z[i+1:]) for i in range(1,len(z)) if z[i]==minus(z[0]))/diag(z[0])
 @lru_cache(None)
 def stat(z,l):
  if l==0:return wick(z)
  if not z:return 0.
  return (2*sum(stat(p,l) for p in lap(z))+sum(t*stat(p,l-1) if l>1 else t*wick(p) for p,t in vertex(z)))/rate(z)
 # free cross pairings grouped by their propagation rate
 def gauss(z,y):
  if not z:
   a=wick(y)
   if a:yield 0.,a
   return
  k=minus(z[0]);q=diag(k)
  for i in range(1,len(z)):
   if k==z[i]:
    for x,b0 in gauss(z[1:i]+z[i+1:],y):yield x,b0/q
  for i in range(len(y)):
   if k==y[i]:
    for x,b0 in gauss(z[1:],y[:i]+y[i+1:]):yield x+q,b0/q
 def movie(x,y,L):
  terms=[(x,y,L),(y,x,L)]
  for z,w in ((x,y),(y,x)):
   for p,t in vertex(z,True):
    if L==2:terms.extend([(p,w,1),(w,p,1)])
  rows=[];cols=[];data=[];ini=[];ix={}
  def add(i,j,t):
   rows.append(i);cols.append(j);data.append(t)
  for i,(z,w,l) in enumerate(terms):
   ix.setdefault((z,w,l),i)
   if l==0:
    ini.append(1.);add(i,i,-z);continue
   ini.append(stat(tuple(sorted(z+w)),l));add(i,i,-rate(z))
   def put(key,t):
    if key not in ix:ix[key]=len(terms);terms.append(key)
    add(i,ix[key],t)
   for p in lap(z):put((p,w,l),2.)
   for p,t in vertex(z):
    if l>1:put((p,w,l-1),t)
    else:
     for e,j in gauss(p,w):put((e,(),0),t*j)
  D=expm_multiply(csr_matrix((data,(rows,cols)),shape=(len(ini),)*2),np.array(ini),start=0,stop=2*h,num=3)
  out=D[:,0]-D[:,1]
  if L==1:return out
  mix=0.
  for sign,(z,w) in zip((1,-1),((x,y),(y,x))):
   for p,t in vertex(z,True):
    mix+=sign*t*(D[:,ix[p,w,1]]-D[:,ix[w,p,1]])
  return np.stack([out,mix],axis=1)
 j=movie(u,v,2)
 f=j[2]-sum(exp(-h*rate(p)) for p in [u,v])*j[1]
 print('raw',s,m,h,'A gg,gp',j[1],j[2],'filter',f,'B complex',movie((a,),(b,d),1)[1])
 if s==1:assert abs(j[1,0]+.01879480441430)<1e-13
 from filter import calc
 assert max(abs(f-calc(s,m,h)[0].sum(0)))<1e-13
if __name__=='__main__':
 np.set_printoptions(precision=13)
 for s,m,h in [(1,1,.1),(9,1,.004),(9,2.670105867352688,.004),(9,2.670105867352688,.008)]:solve(s,m,h)
