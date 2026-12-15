"""Disaggregate the exact stationary equation using the existing projected moments."""
from propagate import B,P,H,q,static,canon,here
from lift import tuples,w,zero,orb,load
from itertools import combinations
from functools import lru_cache
import numpy as np
table,Y=static()
@lru_cache(None)
def raw(z):
 val=Y[1:,table[len(z)][canon(np.array([z],dtype=int))[0]]].copy()
 # Wick product expansion: all nonempty disjoint matchings.
 def extend(p,first,factor):
  nonlocal val
  for j in range(first,len(p)):
   for k in range(j+1,len(p)):
    if p[j]+p[k]!=122:continue
    t=p[:j]+p[j+1:k]+p[k+1:]
    c=factor/q[p[j]]
    val+=c*Y[1:,table[len(t)][canon(np.array([t],dtype=int))[0]]]
    extend(t,j,c)
 extend(z,0,1.)
 return val
m=raw((zero,))
@lru_cache(None)
def centered(z):
 if zero not in z:return raw(z)
 ids=[k for k,r in enumerate(z) if r==zero]
 return sum((-m)**n*raw(tuple(x for j,x in enumerate(z) if j not in sub))
            for n in range(len(ids)+1) for sub in combinations(ids,n))
def M(z):return centered(tuple(sorted(z)))
def power(k):return M((k,122-k))
r=m*m+sum(power(i) for i in range(123))
def split(legs):
 T=M(legs)
 terms=np.zeros((6,2))
 for index,i in enumerate(legs):
  j,k=legs[index-2],legs[index-1]
  terms[0]+=.04*w(P[j],P[k])*power(j)*power(k)
  terms[1]-=m*power(j)*power(k)
  for (a,b),count in tuples(2,P[i]):
   fourth=M((a,b,j,k))-((a+j==122)+(a+k==122))*power(j)*power(k)
   terms[2]+=count*(.02*w(P[a],P[b])-m/2)*fourth
  for abc,count in tuples(3,P[i]):
   z=abc+(j,k)
   fifth=M(z).copy()
   for u,v in combinations(range(5),2):
    if z[u]+z[v]!=122:continue
    val=power(z[u])*M(tuple(z[l] for l in range(5) if l not in (u,v)))
    fifth-=val
    if v>=3:terms[3]-=count*val/6
   terms[4]-=count*fifth/6
 rate=sum(1+9*sum(x*x for x in P[l]) for l in legs)+1.5*r
 terms[5]=rate*T
 print('m,r',m,r,'triad',T,'rate',rate)
 print('direct, shift, fourth, cross, fifth, lhs',terms)
 print('defect',terms[:5].sum(0)-terms[5])
 ix,A,D=load(5)
 # These are degree-three tests. L sends them only through degree five.
 defect=(A+.02*D)[ix[orb(legs)]]@Y[1:,:len(ix)].T
 np.testing.assert_allclose(terms[:5].sum(0)-terms[5],defect.ravel(),rtol=0,atol=1e-15)
 return terms
out=split(B)
perp=split((H[1,0,0],H[0,1,0],H[-1,-1,0]))
np.savez(here/'connected.npz',mean=m,r=r,B=out,perp=perp)
