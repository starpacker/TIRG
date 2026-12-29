from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json,hashlib
root=Path(__file__).resolve().parent.parent
src=root/'tirg_actual_A_joint_hodge_control/total.py'
e={'__file__':str(src)}
exec(src.read_text().split("orig=e['coeff'];")[0],globals(),globals())
# variables root,src,e now refer to total.py context; true one-mode lower active.
base=e['coeff'];a,b0,c=e['a'],e['b'],e['c']
def make(kind):
 e['coeff']=base if kind !='sum' else lambda k,l,kk:base(k,l,'J')+base(k,l,'lambda')
 return [e['source'](a,c,kind),e['source'](b0,b0,kind)]
D={kind:make(kind)for kind in ['J','lambda','sum']}
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def rat(a,b):
 assert b[1]<0
 return min(x/y for x in a for y in b),max(x/y for x in a for y in b)
det=sub(mul(D['J'][0],D['sum'][1]),mul(D['J'][1],D['sum'][0]))
out={'actual_interacting_static_D_q_source_rows':{k:[list(map(float,x))for x in v]for k,v in D.items()},'ratio_J':list(map(float,rat(D['J'][1],D['J'][0]))),'ratio_sum':list(map(float,rat(D['sum'][1],D['sum'][0]))),'source_D_rank_det_J_lambda_equals_J_sum':list(map(float,det)),'exact_det':[str(x)for x in det],'strict_rank2':det[0]>0 or det[1]<0}
print(json.dumps(out,indent=2))
