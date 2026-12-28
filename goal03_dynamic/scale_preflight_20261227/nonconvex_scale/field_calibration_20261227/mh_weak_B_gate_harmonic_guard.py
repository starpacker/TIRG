"""Directed roundoff guard for sparse exact rational Gaussian Wick harmonic term."""
from mh_weak_B_gate_harmonic_wick import *
from fractions import Fraction as F
from mpmath import iv
iv.dps=40
from mh_weak_B_short_time_selection import C as Cexact
hr=F(1,1000)
def exact_build():
 W=defaultdict(F);P=defaultdict(F);dd=[1-hr*int(q)for q in Q]
 dr=[1-hr*(F(k)+F(17,10))for k in (9,18,45)]
 cs=[Cexact[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)]
 def add(a,k,c):a[tuple(sorted(k))]+=c
 for t in triidx:
  for l in range(3):
   p,q,r=map(int,(t[(l+1)%3],t[(l+2)%3],t[l]));c=cs[l]/len(triidx)
   add(W,(p,q,r),c*(dd[r]-dd[p]*dd[q]))
   add(W,(p,q,r+N),c);add(W,(r,p,q+N),-c*dd[p]);add(W,(r,q,p+N),-c*dd[q]);add(W,(r,p+N,q+N),-c)
 for k,lst in fcoef.items():
  a=122-k
  for i,j,c in lst:
   co=-hr/2*c*int(Q[k])**2
   add(P,(i,j,a),co*dd[a]);add(P,(i,j,a+2*N),co)
 return {k:v for k,v in W.items() if v},{k:v for k,v in P.items() if v}
def fl(a):
 y=float(a)
 assert np.isfinite(y) and abs(y)>=np.finfo(float).tiny
 # independently verify the conversion is within one relative unit roundoff
 assert abs(F.from_float(y)-a)<=abs(a)*F(1,2**53)
 return y
def reduce2(keys,v,ab):
 inds=np.argsort(keys);keys=keys[inds];v=v[inds];ab=ab[inds]
 st=np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1]
 return keys[st],np.add.reduceat(v,st),np.add.reduceat(ab,st)
def run():
 W,P=exact_build()
 for D0 in (W,P):
  assert all(D0.get(tuple(sorted((k//N)*N+122-k%N for k in t)),F(0))==z for t,z in D0.items())
 wk=np.array(list(W),dtype=np.int16);pk=np.array(list(P),dtype=np.int16);wv=np.array([fl(v)for v in W.values()]);pv=np.array([fl(v)for v in P.values()])
 s=np.array([fl(1/(F(int(k))+F(18,10)))for k in K]+[fl(2*hr)]*(2*N))
 rev=np.r_[np.arange(N)[::-1],np.arange(N)[::-1]+N,np.arange(N)[::-1]+2*N]
 acc={j:([],[],[])for j in (0,2,4,6)};counts={j:0 for j in acc};rawcount=0;minabs=1.;patterns=list(matchings(tuple(range(6))))
 for i in range(0,len(W),16):
  wi=wk[i:i+16];vv=wv[i:i+16]
  ids=np.concatenate((np.repeat(wi,len(P),axis=0),np.tile(pk,(len(wi),1))),axis=1);ids.sort(axis=1);co=(vv[:,None]*pv).reshape(-1)
  for pairs,keep in patterns:
   mask=np.ones(len(ids),bool)
   for a,b in pairs:mask &= ids[:,a]==rev[ids[:,b]]
   if not mask.any():continue
   zz=ids[mask];cv=co[mask]
   for a,b in pairs:cv*=s[zz[:,a]]
   rawcount+=len(cv);minabs=min(minabs,float(np.min(np.abs(cv))))
   key=np.zeros(len(zz),np.uint64)
   for a in keep:key=(key<<np.uint64(9))|zz[:,a].astype(np.uint64)
   kk,v,ab=reduce2(key,cv,abs(cv));m=len(keep);acc[m][0].append(kk);acc[m][1].append(v);acc[m][2].append(ab);counts[m]+=len(kk)
 assert minabs>1e-200 and rawcount<10_000_000
 # Across every coefficient at most rawcount additions, 2 reduction layers,
 # <= 9 input-round/product errors. gamma_(2*rawcount+32) < 3e-9 here.
 # 1e-8 safely bounds relative error on the absolute mass and absolute
 # error on the coefficient normalized by computed mass.
 guard=1e-8;assert (2*rawcount+32)*2**-53/(1-(2*rawcount+32)*2**-53)<guard/2
 out={}
 for m,(keys,vals,ab) in acc.items():
  k,v,ab=reduce2(np.concatenate(keys),np.concatenate(vals),np.concatenate(ab));kk=k.copy();norm=np.ones(len(k));mult=np.ones(len(k));prev=np.full(len(k),-1)
  for _ in range(m):
   a=(kk&np.uint64(511)).astype(int);kk>>=np.uint64(9);mult=np.where(a==prev,mult+1,1);norm*=s[a]*mult;prev=a
  # All nonzero final norm terms and variance terms far above subnormal range.
  assert np.min(norm)>1e-100
  up=(abs(v)+guard*ab)**2*norm
  # norm/square, one addition, and final nonnegative sum bounded by gamma,
  # multiplied by 1+guard with upward nextafter.
  assert np.all(up >= 0) and np.all(np.isfinite(up));assert np.all((up==0)|(up>1e-200))
  upper=float(np.nextafter(np.sum(up)*(1+guard),np.inf))
  out[str(m)]=dict(coefficients=len(k),variance=float(np.sum(v*v*norm)),upper=upper)
 total=sum(iv.mpf(float(z['upper']))for z in out.values());L=iv.sqrt(total)
 res=dict(scope='rigorous directed upper for harmonic leading term only, assuming IEEE binary64 round-to-nearest normal arithmetic, exact rational inputs; not total gate bound',raw_terms=rawcount,minimum_nonzero_contribution=minabs,coefficient_relative_mass_guard=guard,chaoses=out,total_second_moment_upper=float(np.nextafter(float(total.b),np.inf)),L2_upper=float(np.nextafter(float(L.b),np.inf)))
 print(res,flush=True);(Path(__file__).parent/'MH_WEAK_B_GATE_HARMONIC_GUARD.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':run()
