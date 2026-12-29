from pathlib import Path
from fractions import Fraction as F
import contextlib,io,json
root=Path(__file__).resolve().parent.parent
src=root/'tirg_actual_score_weighted_residual/check.py';e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text(),e)
R0,R2,R4=e['ranktot'];d=e['d'];c=e['c'];s=e['s'];W=e['W'];alpha=e['alpha']
const=d*sum(c(k,(0,0,0))*s(k)for k in W)+alpha
# Rank-one Gaussian chaos fourth-moment ratio maximizes each rank by product formula + contraction Cauchy: rank2=15, rank4=639.
D=F('9.665');sqrtup=e['sqrtup'];fourth=lambda x:sqrtup(sqrtup(x))
res4=fourth(D)*(abs(const)+fourth(F(15))*sqrtup(R2)+fourth(F(639))*sqrtup(R4))
b=F('2.256')
# actual even Poincare & centered odd score equation: U^4 <= b^4+2 U^2 res4^2.
U=sqrtup(res4**2+sqrtup(res4**4+b**4))
a3=Path(__file__).with_name('agent3_score_reference.py')
v={'__file__':str(a3)}
exec(a3.read_text().split('u=F(500)')[0],v)
def norm(m):return v['norm'](m,1)
def interp(m):return v['rootup'](b**(m-2)*U**2,m)
vals=[(interp(m)*norm(m),m)for m in range(2,11)]
best,m=min(vals)
assert U<F(30) and best<F(500)
out={'scope':'true second-density coefficient source remainder after explicit shifted score trial; not Poisson remainder of trial source',
 'rank0_shifted_const':float(const),'rank2_gauss_energy':float(R2),'rank4_gauss_energy':float(R4),
 'actual_shifted_R_L4_upper':float(res4),'actual_shifted_score_error_L4_upper':float(U),
 'actual_shifted_score_error_L2_upper':float(b),'weighted_V_error_L2_upper':float(best),'best_m':m,
 'exact_error_upper':str(best),'weighted_V2m':{str(m):float(norm(m))for m in range(2,11)},
 'error_caps':{str(m):float(vv)for vv,m in vals}}
print(json.dumps(out,indent=2))
