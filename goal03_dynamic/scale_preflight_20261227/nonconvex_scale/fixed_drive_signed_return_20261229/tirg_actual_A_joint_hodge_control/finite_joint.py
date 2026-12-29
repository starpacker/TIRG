from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
import contextlib,io,json,sys
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/finite.py'
def setup(bb=False):
 e={'__file__':str(src)}
 old=sys.argv;sys.argv=[str(src),'0']+(['--bb'] if bb else [])
 with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('fee1b=')[0],e)
 sys.argv=old;return e
f=setup();g=setup(True)
ratio=F('.655');h=F(1,250)
def comb(r):
 p=defaultdict(F,g['Rg'])
 for k,v in f['Rg'].items():p[k]-=r*v
 return p
ng=f['norm_grad'];ell=f['lf'];lamG=g['lg'];lamF=f['lg']
assert lamF>lamG
rlo=ratio*(1-(lamF-lamG)*h) 
# convex in r; actual e^-diff in [1-diff*h,1].
G2sq=max(sum(ng(comb(r)).values())for r in (rlo,ratio))
G2=f['sqrtup'](f['D']*G2sq)
# Use original safe Gaussian hypercontractivity per rank, with squared norms maximized at both endpoints.
q= [ng(comb(r))for r in (rlo,ratio)]
G4safe=f['fourthup'](f['D'])*sum(f['sqrtup'](F(3**n))*f['sqrtup'](max(x.get(n,F(0))for x in q))for n in (1,3))
# First error keep separately. Second and third use joint drG-rdrF.
def f1(e):
 a,b=e['a'],e['b']
 return e['avg_damped'](e['lf'],e['lg'])*(e['F2']*(e['rowM'](a,b)+e['rowM'](b,a))+e['F4']*(e['res_factor'](a)*e['Xb4']+e['res_factor'](b)*e['Xa4']))
fee1=f1(g)+ratio*f1(f)
fee2=g['avg_damped'](lamG,ell)*G2*(g['rowM'](g['c'])+g['res_factor'](g['c']))
fee3=g['N']*h*h/6*g['F4']*G4safe
marg=-F(json.load(open(Path(__file__).with_name('dual_total.json')))['exact_negative_upper'])
x=h*(ell+lamG)/2
atten=1-x+x*x/2-x**3/6
main=marg*atten
full=main-fee1-fee2-fee3
DF=list(map(F,json.load(open(Path(__file__).with_name('total.json')))['F_exact']))
qhi=F(json.load(open(root/'fn_history_R3_odd_source_ritz/LEDGER.json'))['actual_Gram_diag'][0][1])
partial=abs(DF[1])*h*full/qhi
assert full>0 and partial>F('0.0000095')
print(json.dumps({'partially_propagated_static_D_determinant_lower':float(partial),'ratio':float(ratio),'joint_G2_upper':float(G2),'sum_original_G2':float(g['G2']+ratio*f['G2']),'joint_G4_safe':float(G4safe),'fees':[float(z)for z in (fee1,fee2,fee3)],'normalized_total_fee':float(fee1+fee2+fee3),'main_lower':float(main),'margin':float(full),'finite_h_upper':float(-h*full),'exact_guard':full>0},indent=2))
