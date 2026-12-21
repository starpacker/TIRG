"""Generate exact Gaussian coefficient costs for all three marked directions."""
from pathlib import Path
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.six_static.check import (F,comb,prod,ceil,product,lru_cache,
                          costs,orders,K,exponent,coef,q,up,out,json,orbit)
from collections import defaultdict
def combos(slot):
 e=[1,2,1]
 e[slot]-=1
 for w in product(*(range(x+1) for x in e)):
  c=prod(comb(l,m) for l,m in zip(e,w))
  tag=''.join(str(x+(i==slot)) for i,x in enumerate(w))
  yield w,c,tag
@lru_cache(None)
def sector(tag,inv):
 if tag=='121':return F(1,48)
 assert inv>0
 n=ceil(F(1,2)/inv)
 l=n-1
 a=(1-2*l*inv)/2
 y=up(coef(tag,l) if l else F(1),inv-a)*up(coef(tag,n),a)
 return min([y]+[up(coef(tag,t), F(1,2*t)) for t in range(n+1,4)])
@lru_cache(None)
def cross(i,j,inv):
 if i=='121':return F(1,48)*sector(j,inv)
 if j=='121':return F(1,48)*sector(i,inv)
 return sector(i,inv/2)*sector(j,inv/2)
@lru_cache(None)
def zero(m,inv):
 if m==0:return F(1)
 n=ceil(m/(2*inv))
 a=(m-2*(n-1)*inv)/2
 return up(F(exponent(n-1))/q[0]**(n-1),inv-a)*up(F(exponent(n))/q[0]**n,a)
def tables(slot,Z):
 data=defaultdict(list)
 for i in range(Z+1):
  for w,u,wi in combos(slot):
   for v,t,vi in combos(slot):
    key=(i,)+tuple(x+y for x,y in zip(w,v))
    data[key].append((wi,vi,u*t*comb(Z,i)*[6,12,24][slot]))
 return data
def term(Z,key,arr,r):
 i,*w=key
 m=sum(key)
 inv=1-F(m)/r
 return sum(k*cross(wi,vi,inv) for wi,vi,k in arr)*zero(Z-i,inv)
def table(slot,Z):
 grp=defaultdict(list)
 tot=F()
 for key,arr in tables(slot,Z).items():
  n=sum(key)
  if n==0:
    tot=term(Z,key,arr,F(2))
    continue
  vals=[]
  for r in orders:
   if r<n or (r==n and n!=Z+6):continue
   S,B,e=costs(r)
   C=term(Z,key,arr,r)
   i,a,b,c=key;m=a+b+c
   h=min(F(m),2*n/r)
   v=up(B,h/2)*up(S,F(n)/r-h/2)
   if n>h:
    v*=up(F(i)/(n-h),F(i,2))*up((m-h)/(n-h),(m-h)/2)
   if h:v*=prod(up(F(l,m),F(l,2))*up(1/(k+e),h*l/(2*m)) for k,l in zip(K,(a,b,c)))
   vals.append((v*C,C,r))
  value,C,r=min(vals)
  grp[r].append((key,C,value))
 return tot,grp
