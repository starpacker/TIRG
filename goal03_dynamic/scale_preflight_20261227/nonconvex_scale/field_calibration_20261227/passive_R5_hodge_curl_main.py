"""Exact low-degree true Gibbs Hodge curl primary component.
Full W=delta_mu B+Z; K=<beta,delta_mu B>+<V,(I-Pgrad)Z>.
No full coefficient claim; cross of Y,Z remains separate.
"""
from passive_R5_weak_C_sym_native import *
from pathlib import Path
def hctx():
 q=list(context());mb=Fr(6547816333015511,2251799813685248)
 q[3]=mb;q[4]=[1/(Fr(k)+mb)for k in q[2]];q[5]=[Fr(1)]*3
 return tuple(q)
def curl(ctx,i):
 M,ex,K,m,s,S2,neg,*_=ctx;N=M.N;g=be(M.g);Q=defaultdict(Fr);rows=[]
 path=HERE/'fn_field_R5_primal'/f'HODGE_B{i}_RATIONAL.txt'
 for line in path.read_text().splitlines()[1:]:
  a=list(map(int,line.split()));k,l,n=a[:3];w=tuple(a[3:3+n]);c=Fr(*a[-2:]);rows.append((k,l,w,c))
  p=M.idx.get(tuple(M.keys[k]+M.keys[l]))
  if p is None:continue
  z=-g*Fr(K[l]+K[p]-K[k])*c
  Q[tuple(sorted(w+(p,)))]+=z
  for j,wj in enumerate(w):
   if wj==neg(p):Q[w[:j]+w[j+1:]]+=z*s[p]
 Q={t:c for t,c in Q.items()if c}
 assert all(Q[tuple(sorted(neg(i)for i in t))]==c for t,c in Q.items())
 # independent numeric fixture: central diff beta component along formal
 # complex Fourier coordinate ∂_{X_-l}; polynomial beta convolution exact.
 from math import prod
 z0=np.arange(N)-M.i0;X=.021*np.cos(z0*.417)+.017j*np.sin(z0*.721)
 @lru_cache(None)
 def Wi(t):
  if not t:return 1+0j
  z=X[t[0]]*Wi(t[1:])
  for j,v in enumerate(t[1:],1):
   if v==neg(t[0]):z-=float(s[t[0]])*Wi(t[1:j]+t[j+1:])
  return z
 def beta_component(k,xx):
  sm=0j
  for j,p in enumerate(M.keys):
   q=M.idx.get(tuple(M.keys[k]-p))
   if q is not None:sm+=float(g)*(K[j]+K[q]-K[k])/2*xx[j]*xx[q]
  return sm
 cache={};direct=0j
 for k,l,w,c in rows:
  if (k,l) not in cache:
   e=1e-5;xp=X.copy();xm=X.copy();xp[neg(l)]+=e;xm[neg(l)]-=e
   cache[k,l]=(beta_component(k,xp)-beta_component(k,xm))/(2*e)
  direct-=float(c)*Wi(w)*cache[k,l]
 exact=sum(float(c)*Wi(t)for t,c in Q.items());err=abs(exact-direct)
 assert err<1e-10,(i,err)
 return Q,float(err)
def main():
 ctx=hctx();rows=[]
 for i in range(3):
  Q,err=curl(ctx,i);gauss=moments(ctx,Q);parts=defaultdict(lambda:I(0));mean=I(0);rec=[]
  for n in (2,4):
   if not any(len(t)==n for t in Q):continue
   f0,f1,R=residual_coeff(ctx,Q,n);a0,audit0=native_norm(ctx,f0,3);a1,audit1=native_norm(ctx,f1,2);parts[n+2]+=a0;parts[n]+=a1
   rhs=defaultdict(Fr)
   for t,z in R.items():
    if t:rhs[len(t)]+=z*z*prod(ctx[4][i]for i in t)*prod(factorial(v)for v in Counter(t).values())
   for k,v in rhs.items():parts[k]+=iv.sqrt(ii(v))
   mean+=ii(R.get((),0));rec.append(dict(n=n,r0=up(a0),r1=up(a1),other={k:up(ii(x))for k,x in rhs.items()},audit0=audit0,audit1=audit1))
  sigma=iv.sqrt(sum(v*v for v in parts.values()));mu=ii(Q.get((),0))-mean
  D=I('1.205727436381560');CV=iv.sqrt(D*D-1)
  r=Fr(str(PARAM[5][0]));rb=Fr(-4462154872427011,2251799813685248);u=Fr(5,3);ub=Fr(7505999378950827,4503599627370496)
  m=ctx[3];S=sum(ctx[4]);ell=m-r-u*S/2;N=ctx[0].N
  def U(x):return I(str(__import__('math').nextafter(float(x),float('inf'))))
  # Exact norm of x·∇φ by number operator + trace contraction, and
  # cubic·∇φ by actual decimal Δ residual plus linear term.
  nx=sum((I(n)+iv.sqrt(I(N*n*(n-1))))*iv.sqrt(U(v))/ii(n*m)for n,v in ((int(k),x)for k,x in gauss['variance_by_degree'].items()))
  cub=ii(Fr(6)/u)*(abs(mean)+sigma+ii(abs(ell))*nx)
  g0=be(ctx[0].g);dg=abs(I('.02')*iv.sqrt(I(3)/5)-ii(g0))
  unit=iv.sqrt(U(gauss['sd_upper'])**2+U(max(abs(gauss['mean_lower']),abs(gauss['mean_upper'])))**2)/ii(abs(g0))
  fee=D*(ii(abs(rb-r)+abs(ub-u)*S/2)*nx+ii(abs(ub-u)/6)*cub+dg*unit)
  row=dict(pair=[2,4,5][i],fixture_error=err,gaussian=gauss,controlled_sd_upper=up(sigma),parameter_fee_upper=up(fee),corrected_mean=[lo(mu),up(mu)],actual_primary_interval=[lo(mu-CV*sigma-fee),up(mu+CV*sigma+fee)],audit=rec)
  rows.append(row);print(row['pair'],row['actual_primary_interval'],row['controlled_sd_upper'],flush=True)
  (HERE/'R5_PASSIVE_HODGE_CURL_MAIN.json').write_text(json.dumps(dict(scope='actual Hodge curl primary only, inverse residual cross unpriced; binary parameter and g fee explicitly paid',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
