"""Exact combinatorial Gaussian Wick contraction of leading harmonic W*P term.
Linearized proposal only for this term; IEEE coefficients and accumulation,
not a rigorous total bound or physical/model substitution.
"""
import numpy as np,math,json
from collections import defaultdict
from pathlib import Path
from mh_weak_B_gate_hermite_line import triidx,C
from mh_weak_B_short_time_selection import fcoef
from mh_augmented_direction_covariance import K,Q,h
N=123;d=1-h*Q
def build():
 W=defaultdict(float);P=defaultdict(float)
 def add(a,k,c):
  a[tuple(sorted(k))]+=c
 for t in triidx:
  for l in range(3):
   p,q,r=t[(l+1)%3],t[(l+2)%3],t[l];c=C[l]/len(triidx)
   add(W,(p,q,r),c*(d[r]-d[p]*d[q]))
   add(W,(p,q,r+N),c)
   add(W,(r,p,q+N),-c*d[p]);add(W,(r,q,p+N),-c*d[q])
   add(W,(r,p+N,q+N),-c)
 for k,lst in fcoef.items():
  a=122-k
  for i,j,c in lst:
   co=-h/2*float(c)*Q[k]**2
   add(P,(i,j,a),co*d[a]);add(P,(i,j,a+2*N),co)
 return {k:v for k,v in W.items() if v},{k:v for k,v in P.items() if v}
def matchings(ids,pairs=(),keep=()):
 if not ids:yield pairs,keep;return
 i=ids[0]
 yield from matchings(ids[1:],pairs,keep+(i,))
 for j in range(1,len(ids)):
  yield from matchings(ids[1:j]+ids[j+1:],pairs+((i,ids[j]),),keep)
def reduce(keys,weights):
 inds=np.argsort(keys);keys=keys[inds];weights=weights[inds]
 st=np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1]
 return keys[st],np.add.reduceat(weights,st)
def run():
 W,P=build();wk=np.array(list(W),dtype=np.int16);pk=np.array(list(P),dtype=np.int16)
 wv=np.array(list(W.values()));pv=np.array(list(P.values()))
 s=np.r_[1/(K+1.8),np.repeat(2*h,2*N)]
 rev=np.r_[np.arange(N)[::-1],np.arange(N)[::-1]+N,np.arange(N)[::-1]+2*N]
 acc={j:([],[]) for j in (0,2,4,6)};counts={j:0 for j in acc};patterns=list(matchings(tuple(range(6))))
 for i in range(0,len(W),16):
  wi=wk[i:i+16];vv=wv[i:i+16]
  ids=np.concatenate((np.repeat(wi,len(P),axis=0),np.tile(pk,(len(wi),1))),axis=1)
  ids.sort(axis=1);co=(vv[:,None]*pv).reshape(-1)
  for pairs,keep in patterns:
   mask=np.ones(len(ids),bool)
   for a,b in pairs:mask &= ids[:,a]==rev[ids[:,b]]
   if not mask.any():continue
   zz=ids[mask];cv=co[mask]
   for a,b in pairs:cv*=s[zz[:,a]]
   m=len(keep)
   key=np.zeros(len(zz),np.uint64)
   for a in keep:key=(key<<np.uint64(9))|zz[:,a].astype(np.uint64)
   k2,v2=reduce(key,cv)
   acc[m][0].append(k2);acc[m][1].append(v2);counts[m]+=len(k2)
 print('monomial counts W P',len(W),len(P),'pattern chunks',counts,flush=True)
 out={}
 for m,(keys,vals) in acc.items():
  k,v=reduce(np.concatenate(keys),np.concatenate(vals));kk=k.copy();norm=np.ones(len(k));mult=np.ones(len(k));prev=np.full(len(k),-1)
  for _ in range(m):
   a=(kk&np.uint64(511)).astype(int);kk>>=np.uint64(9)
   mult=np.where(a==prev,mult+1,1);norm*=s[a]*mult;prev=a
  # Coefficients real and inversion symmetric, so norm=sum c^2 times Wick norm.
  out[str(m)]=dict(coefficients=len(k),variance=float(np.sum(v*v*norm)))
 tot=sum(r['variance']for r in out.values())
 res=dict(scope='harmonic-only linear-proposal Gaussian algebra, non-directed IEEE accumulation, no strict bound',W_monomials=len(W),P_monomials=len(P),chaoses=out,total_second_moment=tot,L2=math.sqrt(tot))
 print(res,flush=True);(Path(__file__).parent/'MH_WEAK_B_GATE_HARMONIC_WICK.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':run()
