from pathlib import Path
import contextlib,io,json
src=Path(__file__).with_name('ward_joint.py');env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('C=defaultdict(F,N2)')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
from math import factorial,comb,isqrt
def sqrtup(x,L=10**14):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
low=plus((N1,F(1)),({w:v for w,v in Bvc.items()if len(w)<=3},F(1)))
C=defaultdict(F,N2)
for w,v in low.items():
 for z,t in S.items():
  for zz,u in wigprod(w,z):C[orb(zz)[0]]+=v*t*u
C={w:v for w,v in C.items()if v};base_sd=sqrtup(sqn(C))
Bn=sqn({w:v for w,v in Bvc.items()if len(w)==5});Sn={n:sum(v*v*norm(w)for w,v in S.items()if len(w)==n)for n in (1,3)}
P=defaultdict(F)
for n,x in Sn.items():
 for r in range(min(n,5)+1):
  l=n+5-2*r
  P[l]+=factorial(r)*comb(n,r)*comb(5,r)*sqrtup(F(factorial(l),factorial(n)*factorial(5))*x*Bn)
# combine per chaos rank (rank8 no base), not triangle whole sd
rank=defaultdict(F)
for l in set(map(len,C))|set(P):
 if l:rank[l]=sqrtup(sqn({w:v for w,v in C.items()if len(w)==l}))+P[l]
print(json.dumps({'mean_K_exact':str(C.get((),0)),'mean_K':float(C.get((),0)),'sd_low_exact_centered':float(base_sd),'sd_rank5_product_upper':float(sqrtup(sum(v*v for v in P.values()))),'sd_K_split_upper':float(sqrtup(sum(v*v for v in rank.values()))),'rank_K_upper':{k:float(v)for k,v in rank.items()}},indent=2))
