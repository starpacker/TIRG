"""Independent exact replay of joint gated overlap and ungated singleton supports."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import hashlib,json,sys
sys.set_int_max_str_digits(0)
P=Path(__file__).resolve().parent;fp=P/'JOINT_M_GATE_FORMS.json';f=json.load(open(fp));j=json.load(open(P/'JOINT_M_GATE_SUPPORT.json'))
assert j['forms_sha256']==hashlib.sha256(fp.read_bytes()).hexdigest()
A=[list(map(F,row))for row in f['matrix']];K=[list(map(F,row))for row in f['inverse_gram']];V=[list(map(F,row))for row in f['source_gram']];center=list(map(F,f['source_center']))
assert len(A)==len(K)==10 and len(V)==5 and f['matrix_sha256']=='bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec'
def up(x):
 assert x>=0;S=10**60;n=isqrt(x.numerator*S*S//x.denominator);return F(n+(n*n*x.denominator<x.numerator*S*S),S)
def q(M,w):return sum(M[i][j]*x*y for i,x in enumerate(w)for j,y in enumerate(w))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
cost=[F(x)*up(1/F(f['floor'])) for x in f['residual_l2_upper']];k=F(f['k']);dm=F(f['d']);eps=F('.345526233362120686')
for row in j['results']:
 w=list(map(F,row['w']));v=q(V,w);assert v>0
 sups=[]
 for sign,s0 in zip((1,-1),row['directions']):
  w0=[sign*x for x in w];b=s0['beta']
  if b is None:sup=eps*up(v)
  else:
   b=list(map(F,b));assert b[0]==1
   i=next(i for i,x in enumerate(w0)if x);lam=b[5+i]/w0[i];assert b[5:]==[lam*x for x in w0]
   Q=q(A,b)+(up(q(K,b))+dot(list(map(abs,b)),cost))**2
   d=dm/v;sup=(-lam+up(lam*lam+d*Q/k))/(2*d)
  assert sup==F(s0['support']);sups.append(sup)
 assert list(map(F,row['interval']))==[dot(w,center)-sups[1],dot(w,center)+sups[0]]
tail=F('3.8258314310230706e-8')+F('1e-22')
pre=json.load(open(P.parent/'fn_history_original_typical/fn_field_typical_original_preflight/EXP_LAMBDA1_M_OVERLAP_PREFLIGHT.json'))
assert tail>=F(pre['tail_grid'][-1]['tail_upper_exact'])
loM,hiM=map(F,j['results'][0]['interval'])
for row in j['results'][2:]:
 a=F(row['r']);lo,hi=map(F,row['interval'])
 assert list(map(F,row['M_lambda_true_interval']))==[lo+min(a*loM,a*hiM)-tail,hi+max(a*loM,a*hiM)+tail]
assert list(map(F,j['interval']))==[max(F(x['M_lambda_true_interval'][0])for x in j['results'][2:]),min(F(x['M_lambda_true_interval'][1])for x in j['results'][2:])]
print('exact joint frozen proposals, all supports and outward tail PASS')
