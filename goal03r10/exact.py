"""Rational high-block assembly. Orthonormalization replaced by dyadic congruence."""
from scalar import a,b,c,e,r,F
from pathlib import Path
from itertools import combinations_with_replacement
from math import prod
import sys,numpy as np
here10=Path(__file__).resolve().parent
sys.path.insert(0,str(here10.parent/'goal03r9'))
import proof
from proof import P,H,q,orbit,mult
def basis(k):
 reps=proof.reps
 reps.clear()
 norm={}
 def insert(z):
  orb=orbit(z)
  p=min(orb)
  for t in orb:reps[t]=p
  norm[p]=F(mult(p),len(orb))/prod(q[i] for i in p)
 insert(())
 for length in range(2,k+1):
  for t in combinations_with_replacement([j for j in range(123) if j!=61],length-1):
   i=H.get(tuple(-sum(P[j][d] for j in t) for d in range(3)))
   if i is None or i==61 or i<t[-1] or t+(i,) in reps:continue
   insert(t+(i,))
 assert len(norm)=={2:10,3:54,4:782}[k]
 return norm
def assemble(k):
 norm=basis(k)
 idx=dict(zip(norm,range(len(norm))))
 # positive matrix U P0 - V - (I-P0) with the harmonic oscillator potential included
 d=[F(2)**round(-.5*np.log2(float(norm[p]*(sum(q[i] for i in p) if p else 1)))) for p in norm]
 from collections import defaultdict
 terms=defaultdict(F)
 for p,i in idx.items():
  rate=sum(q[j] for j in p)
  diagonal=[rate-r/2-(i!=0),0,r*r/4,r/12]
  if not i:diagonal=[x+y for x,y in zip(diagonal,[a,b,-c,-e])]
  for u,x in enumerate(diagonal):terms[u,i,i]+=norm[p]*d[i]**2*x
  for (t,diff,power),v in proof.row(p).items():
   if not v:continue
   j=idx[t]
   if diff:
    if power==3:continue # r H4 /12 added as a diagonal, with lower terms below
    assert power in (0,1)
    w=[0,r/2,0] if power==0 else [-F(1,2),0,r/2]
   else:
    w=[[1,0,0],[0,1,0],[-1/r,0,1]][power]
   for u,x in enumerate(w):
    if x:
     z=norm[t]*d[i]*d[j]*v*x/2
     terms[u,i,j]-=z
     terms[u,j,i]-=z
  terms[0,i,i]+=norm[p]*d[i]**2/(4*r)
  terms[2,i,i]-=norm[p]*d[i]**2/2
  if i%100==0:print('row',i,len(terms),flush=True)
 # round to 2^-40 on each matrix coefficient
 A=np.zeros((4,len(idx),len(idx)),np.int64)
 for key,v in terms.items():A[key]=round(v*2**40)
 assert np.array_equal(A,A.transpose(0,2,1))
 np.savez_compressed(here10/f'poly{k}.npz',A=A)
 return A
if __name__=='__main__':
 for k in (3,4):assemble(k)
