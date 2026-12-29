from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/symmetric.py'
e={'__file__':str(src)}
exec(src.read_text().split('out={}')[0],e)
b=e['e'];s=b['s'];PL=b['PL'];PU=b['PU'];w=b['w'];old=b['pwprod'];neg=b['neg']
def sqrtup(x,D=10**14):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def upper34(x):return sqrtup(x)*sqrtup(sqrtup(x))
# Exact one-mode Wirtinger IBP: E S_i²=2s_i P_i−s_i E[X_i² X_-i W_i] for nonzero complex.
# Zero real mode has factor3 and E X⁴, analogous for real X.
def power(p,q):
 lo,hi=old(p,q)
 if p in (q,neg(q)):
  n=3 if p==(0,0,0) else 2
  lo=max(lo,n*s(p)*PL[p]-s(p)*w(p)*upper34(hi))
 return lo,hi
b['pwprod']=power;b['quartic'].cache_clear()
orig=e['coeff'];e['coeff']=lambda k,l,kind:orig(k,l,'J')+orig(k,l,'lambda')
out={}
for name,x,y in [('F',e['a'],e['c']),('G',e['b'],e['b'])]:
 l,h=e['source'](x,y,'sum');out[name]=[float(l),float(h)];out[name+'_exact']=[str(l),str(h)]
DF=list(map(F,out['F_exact']));DG=list(map(F,out['G_exact']))
qhi=F(json.load(open(root/'fn_history_R3_odd_source_ritz/LEDGER.json'))['actual_Gram_diag'][0][1])
ratio=abs(DG[0])/abs(DF[1]);joint=F(json.load(open(Path(__file__).with_name('dual_J.json')))['exact_negative_upper'])
margin=-joint+(F('.983')-ratio)*F('.030866624569')
det=abs(DF[1])*margin/qhi
assert DF[1]<0 and DG[1]<0 and ratio<F('.655') and det>F('.0285')
out['total_determinant']={'ratio_upper':float(ratio),'negative_joint_margin':float(margin),'static_positive_lower':float(det),'guard':True}
print(json.dumps(out,indent=2))
