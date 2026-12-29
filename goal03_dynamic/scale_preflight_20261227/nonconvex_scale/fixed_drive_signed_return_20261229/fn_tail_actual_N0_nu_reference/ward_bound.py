from pathlib import Path
import json,contextlib,io
src=Path(__file__).with_name('ward_joint.py');env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('C=defaultdict(F,N2)')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
from math import factorial,comb,isqrt
# norm used in first_source gives one Wick monomial norm; S raw coefficients, Bvc orbit totals.
mean=sum(v*S.get(tuple(sorted(map(neg,w))),F(0))*norm(w)for w,v in Bvc.items())
Jc=json.load(open(root/'fn_field_R3_A_r1_peano/CENTER_LEDGER.json'));mu=F(Jc['mean_exact'])+mean
Sn={n:sum(v*v*norm(w)for w,v in S.items()if len(w)==n)for n in (1,3)}
Bn={n:sqn({w:v for w,v in Bvc.items()if len(w)==n})for n in (1,3,5)}
def sqrtup(x,L=10**14):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
P=defaultdict(F)
for n,x in Sn.items():
 for m,y in Bn.items():
  for r in range(min(n,m)+1):
   l=n+m-2*r
   if l:P[l]+=factorial(r)*comb(n,r)*comb(m,r)*sqrtup(F(factorial(l),factorial(n)*factorial(m))*x*y)
sd=sqrtup(sum(v*v for v in P.values()));Ksd=sd+sqrtup(F(Jc['variance_exact']))
print(json.dumps({'mean_sT_Bvc':float(mean),'mean_exact':str(mu),'mean_K':float(mu),'gamma_Bvc_rank_norm_sq':{k:float(v)for k,v in Bn.items()},'sd_sT_Bvc_upper':float(sd),'sd_K_upper':float(Ksd)},indent=2))
