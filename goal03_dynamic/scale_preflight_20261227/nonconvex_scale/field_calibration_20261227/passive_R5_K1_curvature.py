"""Exact curvature bilinear K1 for weak finite-lag B, using curl identity.
f=|X_i/S_i|², h=Re closure. Actual binary rates and g; no physical sampling.
Static K1=⟨L0f,A h⟩+⟨f,A L0h⟩, half convention (skew=2K).
"""
from passive_R5_KB_joint_scalar_overlap import *
from pathlib import Path
from decimal import Decimal,localcontext
import subprocess
F=Fr
PTH=HERE/'fn_field_R5_primal'
def construct(ctx,i):
 M,ex,K,m,s,S2,neg,old,rots=ctx;lam=[F(k)+m for k in K];g=be(M.g);den=prod(S2);scale=F(isqrt(den.numerator),isqrt(den.denominator));assert scale**2==den
 C=defaultdict(F);W=defaultdict(lambda:defaultdict(F))
 for ro in rots:
  ff=(ro[i],neg(ro[i]));alpha=lam[ro[i]]/sum(lam[k]for k in ro)
  for hh in ((neg(ro[0]),ro[1],ro[2]),(ro[0],neg(ro[1]),neg(ro[2]))):
   hco=1/(96*scale)
   for j,q in enumerate(hh):
    rest=hh[:j]+hh[j+1:]
    W[q][tuple(sorted(rest))]+=(F(int(q in ff))-alpha)*hco*2/S2[i]
    for p in ff:
     k=M.idx.get(tuple(M.keys[p]+M.keys[q]))
     if k is not None:C[tuple(sorted(rest+(neg(p),k)))]+=hco*2*g*(K[q]-K[p])/S2[i]
 # W covector, δν W=0: derivative term zero on distinct triads; weighted sum cancels
 div=defaultdict(F)
 for k,B in W.items():
  for t,z in B.items():
   div[tuple(sorted(t+(k,)))]+=lam[k]*z
   assert neg(k)not in t
 assert all(v==0 for v in div.values())
 # physical V_k high-only Gaussian solenoidal β−gradφ_G, exact charge sums
 for k,ww in W.items():
  V=defaultdict(F)
  for q in range(M.N):
   if q==M.i0:continue
   l=M.idx.get(tuple(M.keys[k]-M.keys[q]))
   if l is None or l==M.i0:continue
   vv=g*(lam[q]*(K[q]-K[k])+lam[l]*(K[l]-K[k]))/(lam[k]+lam[q]+lam[l])
   V[tuple(sorted((q,l)))]+=vv
  for t,z in ww.items():
   for y,v in V.items():C[tuple(sorted(t+y))]+=z*v
 C={t:z for t,z in C.items()if z}
 # Gaussian 2-form for W (already Wick normalized since no opposite pair)
 B=defaultdict(lambda:defaultdict(F))
 for l,ww in W.items():
  for t,z in ww.items():
   c=z/(lam[l]+sum(lam[q]for q in t))
   for k,n in Counter(t).items():
    y=list(t);y.remove(k);y=tuple(y)
    B[k,l][y]+=n*c;B[l,k][y]-=n*c
 B={kl:{t:z for t,z in T.items()if z}for kl,T in B.items()};B={kl:T for kl,T in B.items()if T}
 check=defaultdict(lambda:defaultdict(F))
 for (k,l),b in B.items():
  for t,z in b.items():check[k][tuple(sorted(t+(l,)))]-=lam[l]*z
 assert all(check[k].get(t,0)==W[k].get(t,0)for k in set(check)|set(W)for t in set(check[k])|set(W[k]))
 # sign of flux irrelevant for absolute inverse error, but exact real antisym
 assert all(B[k,l][t]==-B[l,k][t]for k,l in B for t in B[k,l])
 for suffix,exact in (('txt',False),('rational',True)):
  with (PTH/f'K1_B{i}.{suffix}').open('w')as f, localcontext()as dc:
   dc.prec=55;f.write(str(sum(map(len,B.values())))+'\n')
   for (k,l),t0 in sorted(B.items()):
    for t,z in sorted(t0.items()):
     f.write(' '.join(map(str,[k,l,len(t),*t]+([z.numerator,z.denominator]if exact else [Decimal(z.numerator)/Decimal(z.denominator)])))+'\n')
 return C,B
def native_b(i):
 from fn_field_R5_primal.hodge_fourth import graphs
 p=PTH/f'K1_B{i}.txt';res=subprocess.run(['./hodge_product_blocks',p.name],cwd=PTH,text=True,capture_output=True,check=True)
 (PTH/f'K1_B{i}_BLOCK.json').write_text(res.stdout);(PTH/f'K1_B{i}_BLOCK.log').write_text(res.stderr)
 j=json.loads(res.stdout,parse_float=str);Z={int(v['degree']):[I(x)for x in v['source_cut_block_square_sum']]for v in j['chaos']};a=iv.sqrt(sum(I(v['variance_upper'])for v in j['chaos']));b=iv.sqrt(iv.sqrt(graphs(Z)[0]))
 D={2:I('1.205727436382'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')}
 norms={p:up(iv.sqrt(d)*iv.exp((1-I(2)/p)*iv.ln(a)+I(2)/p*iv.ln(b)))for p,d in D.items()}
 return min(norms.values()),dict(L2=up(a),L4=up(b),actual_bounds=norms)
def main(order=(2,0,1)):
 ctx=context();rows=[]
 for i in order:
  P,B=construct(ctx,i);ctx1=list(ctx);ctx1[5]=[F(1)]*3;ctx1=tuple(ctx1);Q=wick(ctx1,P);g0=moments(ctx1,Q)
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
  res=evaluate(ctx1,D,0);bn,br=native_b(i)
  # rigorous binary-vs-decimal generator fee, same routine as C
  M,ex,K,m,s,*_=ctx;S=sum(s);ell=m-F(str(PARAM[5][0]))-F(5,3)*S/2;N=M.N
  rb=F(float(M.rs[0]));r=F(str(PARAM[5][0]));u=F(5,3);ub=F(float(M.u))
  nx=sum((I(n)+iv.sqrt(I(N*n*(n-1))))*iv.sqrt(I(v))/ii(n*m)for n,v in ((int(k),x)for k,x in g0['variance_by_degree'].items()))
  dm=max(abs(g0['mean_lower']-res['mean_interval'][1]),abs(g0['mean_upper']-res['mean_interval'][0]))+1e-12
  cub=ii(F(6)/u)*(I(dm)+I(res['sd_upper'])+ii(abs(ell))*nx)
  fee=I('1.205727436382')*(ii(abs(rb-r)+abs(ub-u)*S/2)*nx+ii(abs(ub-u)/6)*cub)+I('1e-10')
  y=I('.268239738011800');rad=y*I(str(bn));cm=res['mean_interval'];sd=I(res['sd_upper']);cv=I('.673630945581');lo1=I(cm[0])-cv*sd-rad-fee;hi1=I(cm[1])+cv*sd+rad+fee
  row=dict(pair=[2,4,5][i],main=res,gaussian=g0,b_norm_upper=bn,b_detail=br,parameter_fee_upper=up(fee),K1_half_skew_interval=[lo(lo1),up(hi1)])
  rows.append(row);print('TOTAL',row['pair'],row['K1_half_skew_interval'],flush=True)
  (HERE/'R5_K1_CURVATURE.json').write_text(json.dumps(dict(scope='exact signed curvature half-skew K1, actual passive binary parameters; not yet finite-lag bound',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
