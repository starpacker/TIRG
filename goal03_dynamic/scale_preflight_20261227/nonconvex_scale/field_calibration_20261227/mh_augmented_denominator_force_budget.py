"""Analytic passive source Gaussian domination for exact MH sign-mixture denominator.
Conservative rational inputs; no physics samples. Display only, not actual Gate D."""
from mh_augmented_direction_covariance import W,K,Q,h
from fractions import Fraction as F
import math,json
from pathlib import Path
roots=[]
g=F(1,50);m=64;S=set(tuple(int(x)for x in q)for q in W);K0={tuple(w):int(k)for w,k in zip(W,K)}
for ai in range(0,21):
 a=F(ai,10);v={q:1/(F(1+K0[q])+a)for q in S};M2=sum(v.values());mean=g*sum(F(K0[q])*v[q]for q in S)
 var=2*g*g*sum(F(9*sum(x*y for x,y in zip(q,l)))**2*v[q]*v[l]for q in S for l in S if tuple(x+y for x,y in zip(q,l))in S)
 # μ/ν_a <= exp(3a²/2 − a M2/2 + M2²/8) from quartic Jensen normalizer + complete square.
 logcap=F(3,2)*a*a-a*M2/2+M2*M2/8;cap=math.exp(float(logcap));Tmean=m*h/2*cap*float(mean*mean+var)
 roots.append(dict(a=float(a),M2=float(M2),force_mean_zero=float(mean),force_vector_var=float(var),log_density_domination=float(logcap),T_mean_upper_display=Tmean))
best=min(roots,key=lambda r:r["T_mean_upper_display"]);print(best)
C=g*g*int(K.max())*int(K.sum());Tcoef=F(m,2000)*C;gamma=1/(24*Tcoef)
out=dict(scope='stationary passive Gaussian domination analytic (numerical display), no physical trajectory or primary upper',N=len(W),Kmax=int(K.max()),sumK=int(K.sum()),force_R2_coef=float(C),T_R2_coef=float(Tcoef),mgf_gamma_strict_lower=float(gamma),best=best,all=roots,denominator_bad_markov=[dict(q_over_passive_floor=math.exp(-a),probability_upper=min(1.,best['T_mean_upper_display']/(2*a)))for a in (0.1,.25,.5,1.,2.)])
(Path(__file__).parent/'MH_AUGMENTED_DENOMINATOR_FORCE_BUDGET.json').write_text(json.dumps(out,indent=2)+'\n')
