from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
import json,hashlib
root=Path(__file__).resolve().parent.parent
src=root/'tirg_fixed_movie_multilag_rank/LEDGER.json';r=json.loads(src.read_text())
def sq(a):return (F(0)if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a))
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sqrtlo(x,d=10**18):return F(isqrt(x.numerator*d*d//x.denominator),d)
out={}
for mass,blocks in r.items():
 R=blocks['3'];rows=[[list(map(F,L[k]['exact']))for k in ['JJ','Jlambda']]for L in R['lags']]
 minors=[sub(mul(rows[i][0],rows[j][1]),mul(rows[i][1],rows[j][0]))for i,j in combinations(range(4),2)]
 detL=sum(sq(x)[0]for x in minors);traceU=sum(sq(iv)[1]for row in rows for iv in row)
 sv=sqrtlo(detL/traceU)
 ray=sqrtlo(sum(sq(add(*row))[0]for row in rows))
 out[mass]={'gaussian_rows_display':[[[float(x)for x in col]for col in row]for row in rows],'min_sigma_lower':float(sv),'uniform_per_element_abs_actual_reference_error_target':float(sv/sqrtlo(F(8))) ,'physical_sum_ray_norm_lower':float(ray),'physical_ray_uniform_row_error_target':float(ray/4),'exact_sigma_lower':str(sv)}
 # To transfer full rank, uniform element error must be strictly < sigma/sqrt8. sqrtlo denominator could slightly overestimate, choose rational sqrt upper.
 d=10**18;su=F(isqrt(8*d*d)+1,d);out[mass]['uniform_per_element_abs_actual_reference_error_target']=float(sv/su);out[mass]['element_target_exact']=str(sv/su)
print(json.dumps({'scope':'Gaussian reference rank budget only; not true u=1 error estimate','reference_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'targets':out},indent=2))
