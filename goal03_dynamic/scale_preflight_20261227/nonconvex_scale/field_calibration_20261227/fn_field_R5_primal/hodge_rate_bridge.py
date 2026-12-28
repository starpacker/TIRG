"""Exact rational frozen-binary camera-rate vs ideal K+a Hodge witness bridge."""
import c_vector as cv
from c_vector import *
rates0=cv.rates[:];rates1=list(map(F,(P/'PARAM.txt').read_text().split()))[6:9]
def compare(i):
 cv.rates=rates0;A=base(i);cv.rates=rates1;B=base(i);cv.rates=rates0
 V={k:{w:B[k].get(w,F(0))-A[k].get(w,F(0))for w in set(A[k])|set(B[k])}for k in set(A)|set(B)}
 W=[(i,j,k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25];ix={k:j for j,k in enumerate(W)}
 with (P/f'HODGE_WDIFF{i}_RATIONAL.txt').open('w')as f:
  f.write(str(sum(1 for d in V.values()for c in d.values()if c))+'\n')
  for k,d in sorted(V.items()):
   for w,c in sorted(d.items()):
    if c:f.write(' '.join(map(str,[ix[k],len(w),*(ix[z]for z in w),c.numerator,c.denominator]))+'\n')
 Q=defaultdict(F);div=defaultdict(F)
 for k,d in B.items():
  l=rates1[{9:0,18:1,45:2}[9*sum(x*x for x in k)]]
  for w,c in d.items():
   q=neg(k);n=w.count(q)
   if n:
    z=list(w);z.remove(q);div[tuple(z)]+=n*c
   div[sortw(w+(k,))]-=l*c
 assert all(v==0 for v in div.values())
 for k,d in V.items():
  for w,c in d.items():
   for w2,c2 in V[neg(k)].items():Q[sortw(w+w2)]+=c*c2
 H=defaultdict(F)
 for w,c in Q.items():
  if c:
   for k,v in wick(w).items():H[k]+=c*v
 E4=sum(v*v*prod(F(factorial(n),(9*sum(q*q for q in k)+m)**n)for k,n in Counter(w).items())for w,v in H.items())
 return dict(pair=[2,4,5][i],actual_binary_rate_OU_divergence_exact=True,Gaussian_Wdiff_L2=U(iv.sqrt(I(H[()]))),Wdiff_Gibbs_L2_upper=U(iv.sqrt(iv.sqrt(I(E4))*iv.mpf('1.205727436382'))))
if __name__=='__main__':
 j=[compare(i)for i in range(3)];print(j)
 (P/'HODGE_RATE_BRIDGE.json').write_text(json.dumps(dict(scope='frozen binary camera rates vs exact K+a; true Gibbs H−1 residual difference paid via vector norm',rows=j),indent=2)+'\n')
