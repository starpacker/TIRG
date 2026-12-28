"""R5 actual interacting passive controlled solenoidal + energy-readout
mixed j*p instantaneous cross witness; exact Hodge integration by parts.
Not frozen camera experiment and not finite-lag KL."""
from passive_R5_KB_joint_scalar_overlap import *
from itertools import permutations,product
F=Fr
def construct(ctx):
 M,ex,K,m,s,S2,neg,old,rots=ctx;g=be(M.g);lam=[F(k)+m for k in K]
 @lru_cache(None)
 def E(p):
  D=defaultdict(F)
  for q in range(M.N):
   l=M.idx.get(tuple(M.keys[p]-M.keys[q]))
   if l is not None:D[tuple(sorted((q,l)))]-=F(1,2)
  return D
 def mul(A,B):
  C=defaultdict(F)
  for t,z in A.items():
   for w,v in B.items():C[tuple(sorted(t+w))]+=z*v
  return C
 def plus(A,B):
  C=defaultdict(F,A)
  for w,v in B.items():C[w]+=v
  return {w:v for w,v in C.items()if v}
 def grad(A):
  D=defaultdict(lambda:defaultdict(F))
  # physical gradient component k = ∂_{X_-k}A
  for t,z in A.items():
   for q,n in Counter(t).items():
    w=list(t);w.remove(q);D[neg(q)][tuple(w)]+=n*z
  return D
 def H(A,B,scale,C):
  # <A, v·D B>=− sum B_kl D_{−l}A D_{−k}B
  Au,Bu=grad(A),grad(B)
  for l,d in Au.items():
   for k,e in Bu.items():
    q=M.idx.get(tuple(-M.keys[k]-M.keys[l]))
    if q is None:continue
    co=2*g*(K[k]-K[l])/(lam[k]+lam[l]+lam[q])
    if not co:continue
    for w,v in d.items():
     for t,z in e.items():C[tuple(sorted(w+t+(q,)))]-=scale*co*v*z
 def ix(p):return M.idx[tuple(p)]
 raw=((1,0,0),(1,1,0),(1,2,0));orients=[tuple(ix(tuple(sg[j]*p[perm[j]]for j in range(3)))for p in raw)for perm in permutations(range(3))for sg in product((-1,1),repeat=3)]
 C=defaultdict(F)
 for a,b,c in orients:
  bb=neg(b)
  U={(min(a,c),max(a,c)):F(1)};V={(bb,bb):F(1)}
  Up=plus(mul(E(a),{(c,):F(1)}),mul(E(c),{(a,):F(1)}))
  Vp=mul(E(bb),{(bb,):F(2)})
  H(Up,V,F(1,48),C);H(U,Vp,F(1,48),C)
 C={t:z for t,z in C.items()if z}
 assert all(C[tuple(sorted(neg(q)for q in t))]==z for t,z in C.items())
 return C
def run():
 ctx=context();P=construct(ctx);ctx1=list(ctx);ctx1[5]=[F(1)]*3;ctx1=tuple(ctx1)
 Q=wick(ctx1,P);g0=moments(ctx1,Q)
 D=defaultdict(lambda:defaultdict(F));rr=defaultdict(F)
 for n in (2,4):
  if not any(len(t)==n for t in Q):continue
  a,b,R=residual_coeff(ctx1,Q,n)
  for G,T,N in ((3,a,n+2),(2,b,n)):
   for t,z in T.items():D[N,G][t]-=z
  for t,z in R.items():rr[t]-=z
 rr[()]+=Q.get((),0)
 for t,z in rr.items():
  n=len(t);D[n,0][t]+=z*F(prod(factorial(v)for v in Counter(t).values()),factorial(n))
 res=evaluate(ctx1,D,0)
 M,ex,K,m,s,*_=ctx;ell=m-F(str(PARAM[5][0]))-F(5,3)*sum(s)/2;N=M.N
 rb=F(float(M.rs[0]));r=F(str(PARAM[5][0]));u=F(5,3);ub=F(float(M.u))
 nx=sum((I(n)+iv.sqrt(I(N*n*(n-1))))*iv.sqrt(I(v))/ii(n*m)for n,v in ((int(k),x)for k,x in g0['variance_by_degree'].items()))
 dm=max(abs(g0['mean_lower']-res['mean_interval'][1]),abs(g0['mean_upper']-res['mean_interval'][0]))+1e-15
 cub=ii(F(6)/u)*(I(dm)+I(res['sd_upper'])+ii(abs(ell))*nx)
 fee=I('1.205727436382')*(ii(abs(rb-r)+abs(ub-u)*sum(s)/2)*nx+ii(abs(ub-u)/6)*cub)+I('1e-12')
 cm=res['mean_interval'];sd=I(res['sd_upper']);cv=I('.673630945581');lo1=I(cm[0])-cv*sd-fee;hi1=I(cm[1])+cv*sd+fee
 row=dict(scope='R5 actual even passive Gibbs controlled explicit solenoidal Gaussian-Hodge drift, energy readout coefficient -1/2 φ², instantaneous 2|2 cross mixed jp derivative half convention; not actual M1 or lag or theta',raw_coeff_count=len(P),gauss=g0,controlled=res,parameter_fee_upper=up(fee),half_mixed_static_interval=[lo(lo1),up(hi1)])
 (HERE/'R5_INTERACTING_READOUT_MIXED_STATIC.json').write_text(json.dumps(row,indent=2)+'\n');print('FINAL',row['half_mixed_static_interval'],flush=True)
if __name__=='__main__':run()
