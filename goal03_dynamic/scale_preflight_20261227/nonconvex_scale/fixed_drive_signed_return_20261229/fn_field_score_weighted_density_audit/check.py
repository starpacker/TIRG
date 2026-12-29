from pathlib import Path
import contextlib,io,json
from fractions import Fraction as F
from math import factorial,prod
root=Path(__file__).resolve().parent.parent
src=root/'tirg_actual_score_weighted_second_density/check.py'
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text(),e)
def mul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def moment(p,m,n):
 a=[1]
 for _ in range(2*m):a=mul(a,p)
 return F(sum(x*prod(range(1,i,2)) for i,x in enumerate(a) if i%2==0),factorial(n)**m)
assert moment([-1,0,1],2,2)==15
assert moment([3,0,-6,0,1],2,4)==639
r2=moment([-1,0,1],3,2);r4=moment([3,0,-6,0,1],3,4)
rt=e['v']['rootup'];sq=e['sqrtup'];b=e['b']
R6=rt(e['D'],6)*(abs(e['const'])+rt(r2,6)*sq(e['R2'])+rt(r4,6)*sq(e['R4']))
U=F('23.900')
assert U**4>b**4 and (U**4-b**4)**3>8*b**2*U**4*R6**6
vals=[(rt(b**(m-2)*U**2,m)*e['norm'](m),m)for m in range(2,11)]
best,m=min(vals)
print(json.dumps({'rank2_normalized_L6_sixth':str(r2),'rank4_normalized_L6_sixth':str(r4),'R6_upper':float(R6),'e4_upper':float(U),'second_density_remainder_caps':{str(m):float(z)for z,m in vals},'best_m':m,'best_upper':float(best),'best_exact':str(best),'all_guards':True},indent=2))
