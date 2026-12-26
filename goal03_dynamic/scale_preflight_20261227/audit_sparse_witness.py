"""Exact rational audit of fixed rounded regression weights; no physical moment transfer."""
from fractions import Fraction as F
from itertools import permutations
from collections import defaultdict
from math import prod
from functools import lru_cache
from pathlib import Path
import json,sys
sys.path.insert(0,'/tmp/tirg-active/goal03_dynamic/density_filter_movie')
from score import tensors,scale,q,noise,rates,neg,E,printq
d=json.load(open('leading_sparse_witness.json'));b=tensors('A')
def canon(W,t):return tuple(t[i]for i in sorted(range(4),key=lambda i:(W[i],t[i])))
def feature(W,pat):
 v=defaultdict(F);N=5-max(pat)
 for j in range(N):
  t=tuple(i+j for i in pat)
  for ti,s in [(t,1),(tuple(4-i for i in t),-1)]:
   v[W,canon(W,ti)]+=F(s,2*N)
   p=sorted(range(4),key=lambda i:(neg(W[i]),ti[i]));V=tuple(neg(W[i])for i in p);u=tuple(ti[i]for i in p)
   v[V,u]+=F(s,2*N)
 return {x:y for x,y in v.items()if y}
@lru_cache(None)
def R(k,i,j):return E(-rates[k]*abs(i-j))/q[k]+(noise()[rates[k]]if i==j else 0)
@lru_cache(None)
def K(W,t,V,u):
 if tuple(sorted(map(neg,V)))!=W:return F()
 return sum(prod(R(W[i],t[i],u[p[i]])for i in range(4))for p in permutations(range(4))if all(W[i]==neg(V[p[i]])for i in range(4)))
def evaluate(row):
 S=defaultdict(F);xx=[]
 for w in row['witnesses']:
  W=tuple(map(tuple,w['modes']));pat=tuple(w['time_pattern']);a=F(round(w['weight']*10**8),10**8)
  xx.append((W,pat,str(a)))
  for h,v in feature(W,pat).items():S[h]+=a*v
 S={x:y for x,y in S.items() if y};l1=sum(abs(v)for v in S.values())
 # Direct covariance with leading score; existing per-coordinate grid audit <2.1e-39.
 ep=sum(F(v*(b[W][0][t]+b[W][1][t]),scale**6)for (W,t),v in S.items())
 vv=sum(v*w*K(W,t,V,u)for (W,t),v in S.items()for (V,u),w in S.items())
 # each covariance matrix entry <=1 in magnitude; noise uncertainty 3e-18 per entry,
 # each Wick matching product difference <=4*4e-18. <=24 matchings -> <4e-16 per pair.
 # use 1e-15*w1^2 for outward arithmetic; actual norm extremely smaller.
 ep_lo=ep-l1*F(1,10**35);ep_hi=ep+l1*F(1,10**35);vv_lo=vv-l1*l1*F('1e-15');vv_hi=vv+l1*l1*F('1e-15')
 assert vv_lo>0
 elo=ep_lo-vv_hi/2;ehi=ep_hi-vv_lo/2
 ref_hi=F('0.0000000167380404268297884')
 return {'n':row['n'],'weights':xx,'L1_weight':float(l1),'score_overlap_interval':[printq(ep_lo,False),printq(ep_hi)],'score_variance_interval':[printq(vv_lo,False),printq(vv_hi)],'reference_achieved_KL_coefficient':[printq(elo,False),printq(ehi)],'reference_fraction_lower':printq(elo/ref_hi,False)}
out={}
for kind,n in [('adjrows',4),('adjrows',6),('tworows',8),('allrows',6)]:
 row=next(x for x in d[kind]if x['n']==n);x=evaluate(row);out[f'{kind}_{n}']=x; print(kind,n,x['reference_fraction_lower'],flush=True)
Path('audit_sparse_witness.json').write_text(json.dumps(out,indent=2)+'\n')
