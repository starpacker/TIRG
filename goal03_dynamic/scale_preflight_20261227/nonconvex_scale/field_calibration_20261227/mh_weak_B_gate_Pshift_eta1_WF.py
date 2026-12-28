"""Pointwise W_lin times projected quadratic f or Qf with exact Wick cross pairings."""
from mh_weak_B_gate_local5_low_product import *
from mh_weak_B_gate_hermite_line import triidx
from mh_augmented_direction_covariance import W as modes,Q,ix
from collections import defaultdict
from math import factorial
vis=np.zeros(N,dtype=bool);vis[triidx.ravel()]=1
def WFnorm(j):
 W0,_=exact_build();assert all(np.all(np.sum(modes[np.array(t)%N],axis=0)==0)for t in W0);F0=defaultdict(F);mean=F(0)
 for a,p in enumerate(modes):
  for b,q in enumerate(modes):
   k=ix.get(tuple(p+q))
   if k is None:continue
   c=-F(1,50)*9*int(np.dot(p,q))*int(Q[k])**j
   if c:F0[tuple(sorted((a,b)))]+=c
   if a+b==N-1:mean+=c*srat[a]
 Wk=np.array(list(W0),np.int16);Wv=np.array([fl(v)for v in W0.values()]);Fk=np.array(list(F0),np.int16);Fv=np.array([fl(v)for v in F0.values()])
 acc={d:([],[],[])for d in (1,3,5)};cnt=0
 # Constant F mean times W0.
 kk=np.zeros(len(Wk),np.uint64)
 for i in range(3):kk=(kk<<np.uint64(9))|Wk[:,i].astype(np.uint64)
 vv=Wv*fl(mean);acc[3][0].append(kk);acc[3][1].append(vv);acc[3][2].append(abs(vv))
 for i in range(0,len(Wk),16):
  ids=np.concatenate((np.repeat(Wk[i:i+16],len(Fk),axis=0),np.tile(Fk,(len(Wk[i:i+16]),1))),axis=1);co=(Wv[i:i+16,None]*Fv[None,:]).reshape(-1)
  for pairs,keep in cross_patterns(3,2):
   mask=np.ones(len(ids),bool)
   for a,b in pairs:mask &= ids[:,a]==rev[ids[:,b]]
   if not mask.any():continue
   zz=ids[mask];v=co[mask];ab=abs(v);cnt+=len(v)
   for a,b in pairs:v*=s[zz[:,a]];ab*=s[zz[:,a]]
   assert np.isfinite(v).all() and np.isfinite(ab).all() and np.all(abs(v)>=np.finfo(float).tiny) and np.all(ab>=np.finfo(float).tiny)
   zz=zz[:,keep].copy();zz.sort(axis=1);key=np.zeros(len(v),np.uint64)
   for z in range(len(keep)):key=(key<<np.uint64(9))|zz[:,z].astype(np.uint64)
   k,v,ab=reduce2(key,v,ab);acc[len(keep)][0].append(k);acc[len(keep)][1].append(v);acc[len(keep)][2].append(ab)
 rows=defaultdict(float)
 for d,(keys,vs,abs_)in acc.items():
  key,v,ab=reduce2(np.concatenate(keys),np.concatenate(vs),np.concatenate(abs_));norm=np.ones(len(key));kk=key.copy();prev=np.full(len(key),-1);mult=np.ones(len(key));a=np.zeros(len(key),int);b=a.copy();c=a.copy()
  for z in range(d):
   m=(kk&np.uint64(511)).astype(int);kk>>=np.uint64(9);mvis=(m<N)&vis[np.minimum(m,N-1)];a+=mvis;b+=(m<N)&~mvis;c+=m>=N
   mult=np.where(m==prev,mult+1,1);norm*=s[m]*mult;prev=m
  assert np.isfinite(norm).all() and np.all(norm>np.finfo(float).tiny)
  sq=(abs(v)+1e-6*ab)**2*norm*(1+1e-6)
  assert np.isfinite(sq).all() and np.all(sq>np.finfo(float).tiny)
  for x in set(zip(a,b,c)):
   mask=(a==x[0])&(b==x[1])&(c==x[2]);rows[x]+=float(sq[mask].sum())
 assert cnt<10_000_000
 out=dict(cross_terms=cnt,rows=[dict(visible=int(a),hidden=int(b),noise1=int(c),variance_guarded=v)for(a,b,c),v in sorted(rows.items())])
 Path(f'MH_WEAK_B_GATE_PSHIFT_ETA1_WF_{j}.json').write_text(json.dumps(out,indent=2)+'\n');print(j,cnt,sum(rows.values()),flush=True)
if __name__=='__main__':WFnorm(0);WFnorm(1)
