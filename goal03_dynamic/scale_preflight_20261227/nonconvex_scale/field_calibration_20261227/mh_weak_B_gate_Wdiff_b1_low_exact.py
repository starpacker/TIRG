"""Exact cross pairing for the lower-chaos part of W mean correction times P reference."""
from mh_weak_B_gate_local5_low_product import *
def read(path,translate=False):
 out={}
 for line in Path(path).read_text().splitlines():
  d,k,c,ab=line.split();t=decode(int(k),int(d))
  if translate:t=tuple(a if a<N else a+N for a in t)
  out[t]=[float(c),float(ab)]
 return out
def run():
 W=read('MH_WEAK_B_GATE_WDIFF_LOW.txt');P=read('MH_WEAK_B_GATE_QUINTIC_B1_LOW.txt',True);_,ph=exact_build()
 for t,c in harmonic_wick(ph).items():
  v=fl(c);z=P.setdefault(t,[0.,0.]);z[0]+=v;z[1]+=abs(v)
 acc={j:([],[],[])for j in (0,2,4,6)};cnt=0
 for dw in (1,3):
  ww={t:v for t,v in W.items()if len(t)==dw};wk=np.array(list(ww),np.int16);wv=np.array(list(ww.values()))
  for dp in (1,3):
   pp={t:v for t,v in P.items()if len(t)==dp};pk=np.array(list(pp),np.int16);pv=np.asarray(list(pp.values()));patterns=list(cross_patterns(dw,dp))
   for i in range(0,len(ww),16):
    wi=wk[i:i+16];vv=wv[i:i+16];ids=np.concatenate((np.repeat(wi,len(pp),axis=0),np.tile(pk,(len(wi),1))),axis=1)
    co=(vv[:,0,None]*pv[:,0]).reshape(-1);mass=(vv[:,1,None]*pv[:,1]).reshape(-1)
    for pairs,keep in patterns:
     mask=np.ones(len(ids),bool)
     for a,b in pairs:mask &= ids[:,a]==rev[ids[:,b]]
     if not mask.any():continue
     zz=ids[mask];cv=co[mask];ab=mass[mask];cnt+=len(cv)
     for a,b in pairs:cv*=s[zz[:,a]];ab*=s[zz[:,a]]
     zk=zz[:,keep].copy();zk.sort(axis=1);key=np.zeros(len(zk),np.uint64)
     for j in range(len(keep)):key=(key<<np.uint64(9))|zk[:,j].astype(np.uint64)
     k,v,a=reduce2(key,cv,ab);r=acc[len(keep)];r[0].append(k);r[1].append(v);r[2].append(a)
 out={}
 for m,(k,v,a) in acc.items():
  k,v,a=reduce2(np.concatenate(k),np.concatenate(v),np.concatenate(a));kk=k.copy();norm=np.ones(len(k));mult=np.ones(len(k));prev=np.full(len(k),-1)
  for _ in range(m):
   j=(kk&np.uint64(511)).astype(int);kk>>=np.uint64(9);mult=np.where(j==prev,mult+1,1);norm*=s[j]*mult;prev=j
  u=float(np.sum((abs(v)+1e-6*a)**2*norm)*(1+1e-6));out[str(m)]=dict(count=len(k),variance=float(np.sum(v*v*norm)),upper=u)
 q=dict(scope='guarded diagnostic actual first-order W shift lower chaos x reference P lower chaos',cross_terms=cnt,chaoses=out,L2_upper=math.sqrt(sum(v['upper']for v in out.values())))
 print(q);Path('MH_WEAK_B_GATE_WDIFF_B1_LOW_PRODUCT.json').write_text(json.dumps(q,indent=2)+'\n')
if __name__=='__main__':run()
