"""Exact rational Gaussian Hodge 2-form for full-orbit OU vector C."""
from c_vector import *
from decimal import Decimal,localcontext
W=[(i,j,k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25];ix={k:i for i,k in enumerate(W)};lam=lambda k:9*sum(x*x for x in k)+m
def normword(w,v):return v*v*prod(F(factorial(n),lam(k)**n)for k,n in Counter(w).items())
def dotdict(a,b):
 return all(a.get(k,0)==b.get(k,0)for k in set(a)|set(b))
def hodge(i):
 A=base(i);Z=defaultdict(lambda:defaultdict(F))
 for k,d in A.items():
  for w,c in d.items():
   for w2,v in wick(w).items():Z[k][w2]+=c*v
 U={k:{w:c/(lam(k)+sum(map(lam,w)))for w,c in d.items()if c}for k,d in Z.items()}
 B=defaultdict(lambda:defaultdict(F))
 for l,d in U.items():
  for w,c in d.items():
   for k,n in Counter(w).items():
    z=list(w);z.remove(k);z=tuple(z)
    B[k,l][z]+=n*c;B[l,k][z]-=n*c
 B={kl:{w:c for w,c in d.items()if c}for kl,d in B.items()};B={kl:d for kl,d in B.items()if d}
 # δν B after Wick cancellation exact: −Σ λ_l :X_l B_kl:
 C=defaultdict(lambda:defaultdict(F))
 for (k,l),d in B.items():
  for w,c in d.items():C[k][sortw(w+(l,))]-=lam(l)*c
 assert all(dotdict(C[k],Z[k])for k in set(C)|set(Z))
 assert all(dotdict(d,{w:-c for w,c in B[l,k].items()})for (k,l),d in B.items())
 # Hermitian physical real field coefficient conjugate symmetry.
 assert all(dotdict(d,{sortw(tuple(neg(v)for v in w)):c for w,c in B[neg(k),neg(l)].items()})for (k,l),d in B.items())
 out=P/f'HODGE_B{i}.txt'
 with out.open('w')as f,localcontext()as ctx:
  ctx.prec=55;f.write(str(sum(len(d)for d in B.values()))+'\n')
  for (k,l),d in B.items():
   for w,c in d.items():f.write(' '.join(map(str,[ix[k],ix[l],len(w),*(ix[z]for z in w)]))+' '+str(Decimal(c.numerator)/Decimal(c.denominator))+'\n')
 exact=P/f'HODGE_B{i}_RATIONAL.txt'
 with exact.open('w')as f:
  f.write(str(sum(len(d)for d in B.values()))+'\n')
  for (k,l),d in sorted(B.items()):
   for w,c in sorted(d.items()):f.write(' '.join(map(str,[ix[k],ix[l],len(w),*(ix[z]for z in w),c.numerator,c.denominator]))+'\n')
 return dict(pair=[2,4,5][i],vector_count=len(Z),B_entries=len(B),monomial_count=sum(len(d)for d in B.values()),exact_delta_B_equal_W=True,exact_antisymmetric=True,exact_reality=True,E_gaussian_B_HS2=U0(I(sum(normword(w,c)for d in B.values()for w,c in d.items()))))
U0=U
if __name__=='__main__':
 rows=[hodge(i)for i in range(3)];print(rows);(P/'HODGE_COEFF.json').write_text(json.dumps(dict(scope='exact rational ideal Gaussian rates and physical real Fourier Hodge tensor; coefficient export decimals55',rows=rows),indent=2)+'\n')
