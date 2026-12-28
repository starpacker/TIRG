"""Combine harmonic + all degree <=3 chaos of local degree5 residual.
Only linearized proposal; exact common-source contractions, independent proposals.
"""
import json,math
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,permutations
from pathlib import Path
import numpy as np
from mh_weak_B_gate_harmonic_guard import exact_build,fl,reduce2
from mh_augmented_direction_covariance import K
N=123
srat=[1/(F(int(k))+F(18,10))for k in K]+[F(1,500)]*(2*N)
s=np.array([fl(z)for z in srat])
rev=np.r_[np.arange(N)[::-1],np.arange(N)[::-1]+N,np.arange(N)[::-1]+2*N]
def decode(k,n):
 a=[]
 for _ in range(n):a.append(k&511);k>>=9
 return tuple(a[::-1])
def cross_patterns(d,e):
 for r in range(min(d,e)+1):
  for a in combinations(range(d),r):
   for b in combinations(range(d,d+e),r):
    for bp in permutations(b):
     ps=tuple(zip(a,bp));keep=tuple(i for i in range(d+e)if i not in a and i not in b)
     yield ps,keep
def harmonic_wick(P):
 out=defaultdict(F)
 def rec(t,left,c):
  if not t:out[tuple(sorted(left))]+=c;return
  a=t[0];rec(t[1:],left+(a,),c)
  for j,b in enumerate(t[1:]):
   if rev[a]==b:rec(t[1:j+1]+t[j+2:],left,c*srat[a])
 for t,val in P.items():rec(t,(),val)
 return {k:v for k,v in out.items()if v}
def run():
 W,P=exact_build();ph=harmonic_wick(P);low={}
 for line in Path('MH_WEAK_B_GATE_QUINTIC_B1_LOW.txt').read_text().splitlines():
  d,k,c,ab=line.split();t=decode(int(k),int(d));t=tuple(a if a<N else a+N for a in t)
  low[t]=[float(c),float(ab)]
 # Include exact harmonic chaos with zero drift model only.
 for t,c in ph.items():
  v=fl(c);z=low.setdefault(t,[0.,0.]);z[0]+=v;z[1]+=abs(v)
 wk=np.array(list(W),np.int16);wv=np.array([fl(v)for v in W.values()])
 acc={j:([],[],[])for j in (0,2,4,6)};cnt=0
 for d in (1,3):
  pd={k:v for k,v in low.items()if len(k)==d}
  pk=np.array(list(pd),np.int16);pv=np.asarray(list(pd.values()));patterns=list(cross_patterns(3,d))
  for i in range(0,len(W),16):
   wi=wk[i:i+16];vv=wv[i:i+16];ids=np.concatenate((np.repeat(wi,len(pd),axis=0),np.tile(pk,(len(wi),1))),axis=1)
   co=(vv[:,None]*pv[:,0]).reshape(-1);mass=(abs(vv[:,None])*pv[:,1]).reshape(-1)
   for pairs,keep in patterns:
    mask=np.ones(len(ids),bool)
    for a,b in pairs:mask &= ids[:,a]==rev[ids[:,b]]
    if not mask.any():continue
    zz=ids[mask];cv=co[mask];ab=mass[mask];cnt+=len(cv)
    for a,b in pairs:cv*=s[zz[:,a]];ab*=s[zz[:,a]]
    zk=zz[:,keep].copy();zk.sort(axis=1)
    key=np.zeros(len(zk),np.uint64)
    for a in range(len(keep)):key=(key<<np.uint64(9))|zk[:,a].astype(np.uint64)
    k2,v2,ab2=reduce2(key,cv,ab);r=acc[len(keep)];r[0].append(k2);r[1].append(v2);r[2].append(ab2)
 # exported low coefficient absolute-mass guard (1e-8 from C++ long double),
 # further product and double accumulation cost far below 1e-6 mass.
 assert cnt<20_000_000
 guard=1e-6
 out={}
 for m,(keys,vals,ab)in acc.items():
  k,v,ab=reduce2(np.concatenate(keys),np.concatenate(vals),np.concatenate(ab));kk=k.copy();norm=np.ones(len(k));mult=np.ones(len(k));prev=np.full(len(k),-1)
  for _ in range(m):
   a=(kk&np.uint64(511)).astype(int);kk>>=np.uint64(9);mult=np.where(a==prev,mult+1,1);norm*=s[a]*mult;prev=a
  var=float(np.sum(v*v*norm));upper=float(np.nextafter(np.sum((abs(v)+guard*ab)**2*norm)*(1+guard),np.inf))
  out[str(m)]=dict(coefficients=len(k),variance=var,upper=upper)
 u=sum(a['upper']for a in out.values())
 res=dict(scope='linearized proposal harmonic plus local residual and quintic B1 lower chaos, cross pairings exact; guarded coefficient arithmetic with independent long-double audit',cross_terms=cnt,chaoses=out,variance_upper=u,L2_upper=math.sqrt(u))
 print(res,flush=True);Path('MH_WEAK_B_GATE_QUINTIC_B1_LOW_PRODUCT.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':run()
