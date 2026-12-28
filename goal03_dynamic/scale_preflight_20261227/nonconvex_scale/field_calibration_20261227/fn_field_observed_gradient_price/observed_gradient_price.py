from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json
N=10**15
def rootn(x,n):
 x=F(x);a=(x*N**n).numerator//(x*N**n).denominator;l=0;h=1
 while h**n<=a:h*=2
 while h-l>1:
  m=(l+h)//2
  if m**n<=a:l=m
  else:h=m
 y=F(l,N);return y if y**n==x else y+F(1,N)
def disp(x,d=12):
 n=10**d;y=-((-x.numerator*n)//x.denominator);return str(y//n)+'.'+str(y%n).zfill(d)
root=Path(__file__).resolve().parents[1];old=json.load(open(root/'fn_field_bc_field_static_score/STATIC_SCORE_PRICE.json'))
T=F('.016');s2=F(1);s4=F(5);m2=s2+T/2;m4=s4+6*s2*T/2+3*(T/2)**2
P2=rootn(m2,2);P4=rootn(m4,4)
I={'A':F('45.446646')/10**6,'B':F('141.382280')/10**6};JSa=F('9.821503')/10**6
ha=min(I['A']/2,2*JSa);hb=I['B']/2
v0=F(old['exact']['v0']);delta=(T+rootn(2*T,2))*v0;so=delta/2
bound2=rootn(2,2)*so
out={'T':str(T),'actual_S_H2_upper':disp(P2),'actual_S_H4_upper':disp(P4),'exact_score2_moment':str(m2),'exact_score4_moment':str(m4),'observed_coarsening':{},'stationary_boundary':{'v0_norm':disp(v0),'delta_w2_upper':disp(delta),'S_o2_upper':disp(so),'weighted_boundary_L2_upper':disp(bound2),'exact_boundary':str(bound2)},'label_Fisher_direct_derivative_L2_upper':disp(P2)}
for key,H in [('A_KL',I['A']/2),('A_JS',ha),('B_KL',hb)]:
 out['observed_coarsening'][key]={'posterior_variance_upper':disp(H),'covariance_L2_upper':disp(rootn(H,4)*P4),'covariance_L1_upper':disp(rootn(H,2)*P2),'exact_H':str(H)}
print(json.dumps(out,indent=2));(Path(__file__).parent/'OBSERVED_GRADIENT_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
