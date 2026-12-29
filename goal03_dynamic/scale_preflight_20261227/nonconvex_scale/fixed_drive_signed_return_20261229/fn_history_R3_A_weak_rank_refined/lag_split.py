"""Exact actual partial-skew 2-lag rank split diagnostic, no physical sampling."""
from pathlib import Path
from fractions import Fraction as F
import contextlib,io,json,sys
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_weak_rank_refined/finite_new.py'
def get(kind):
 v=F('.050490723587') if kind=='F' else F('.081869623197')
 args=sys.argv;sys.argv=[str(src),str(v)]+([] if kind=='F' else ['--bb'])
 e={'__file__':str(src)}
 with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text(),e)
 sys.argv=args
 return e
# Directed exp bounds using alternation on arguments<1.
def expiv(x,N=16):
 t=z=F(1);prev=z
 for k in range(1,N+1):prev=z;t*=(-x)/k;z+=t
 assert N%2==0 and 0<x<1
 return prev,z
def fu(h,rate):return h-rate*h*h/2+rate*rate*h**3/6
def fmean(h,rate):return h/2-rate*h*h/6+rate*rate*h**3/24
rows={}
for kind in ['F','G']:
 e=get(kind);h=e['h'];lf=e['lf'];lg=e['lg'];a,b,c=e['a'],e['b'],e['c'];F2,F4=e['F2'],e['F4'];G2,G4=e['G2'],e['G4'];N=e['N'];Xb4,Xa4=e['Xb4'],e['Xa4'];rm=e['rowM'];rf=e['res_factor']
 L=h*e['marginb'];Tlo=F('.057234480350') if kind=='F' else F('.096364676995')
 U=h*(Tlo+e['totalb'])
 # Xi = J_h(delta_q,E)+J_h(q,delta_E), all actual P and T.
 # use finite gradient residual once, expand other factor by same trial.
 qfee=h*fu(h,lf)*(F2*(rm(a,b)+rm(b,a))+F4*(rf(a)*Xb4+rf(b)*Xa4)+fmean(h,lg)*N*F4*G4)
 Efee=h*fu(h,lg)*(G2*(rm(c)+rf(c))+fmean(h,lf)*N*F4*G4)
 rows[kind]={'L':L,'U':U,'Xi':qfee+Efee,'Xi_q':qfee,'Xi_E':Efee,'lg':lg}
# J_h both strictly negative, exact determinant base positive
Frow,Grow=rows['F'],rows['G'];rate=expiv(h*Grow['lg'])[0]-expiv(h*Frow['lg'])[1]
assert rate>0
base=rate*Frow['L']*Grow['L'];err=Frow['U']*Grow['Xi']+Grow['U']*Frow['Xi']
out={'scope':'actual partial skew rank transfer at h,2h, exact residual bound preflight; NOT full A weak rank','rows':{k:{i:float(x)for i,x in v.items()}for k,v in rows.items()},'base_margin_lower':float(base),'residual_cross_fee_upper':float(err),'ratio_error_margin':float(err/base),'strict_rank_guard':base>err,'required_uniform_Xi_cap_if_equal':float(base/(Frow['U']+Grow['U'])),'exact_base':str(base),'exact_error':str(err)}
print(json.dumps(out,indent=2))
