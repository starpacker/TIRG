"""Joint odd/even mass support and exact static sign-posterior price."""
import sys,json,time
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,ceil
import numpy as np
here=Path(__file__).resolve().parent
ROOT=Path('/tmp/tirg-active/goal03_dynamic');sys.path.insert(0,str(ROOT/'density_outer'))
import signed as sn
space=here.parent/'band144';Q=1<<40;X=10**18
tags=['zero','odd','even','total']
def root(x):
 assert x>=0,x
 return F(isqrt(x*10**44//1)+1,10**22)
def up(x,n=21):
 i=ceil(x*10**n);return str(F(i,10**n))
def waitread(p):
 return json.load(open(p))
def main():
 src=[waitread(here/(t+'_source.json'))if t!='total'else sn.read('density_mark_center/mass')for t in tags]
 direct=[[F(x)for x in row]for row in waitread(here/'direct_poly.json')]
 # Full band proposal + exact integer action in one pass over matrix.
 ys=sn.propose(space,[[q*10**10 for q in m['rhs']]for m in src])
 (here/'answers.json').write_text(json.dumps(ys,separators=(',',':'))+'\n')
 print('proposal done',flush=True)
 zs=sn.exact_mv(space,ys);print('exact product done',flush=True)
 floor=F(1,4096)-F(sn.exact['row_max'],sn.exact['denominator']);assert floor>F(1,8192)
 M=[[F(sum(a*b for a,b in zip(y,z)),Q*X**2)for z in zs]for y in ys]
 assert all(M[i][j]==M[j][i]for i in range(4)for j in range(4))
 er=[root(F(sum((abs(a*10**6-b)+c*10**6)**2 for a,b,c in zip(m['rhs'],z,m['radii'])),(Q*X)**2))for m,z in zip(src,zs)]
 d=F(src[1]['d']);k=F(src[1]['k']);assert d>0
 trial_o=F(src[1]['sigma_g2']);trial_e=F(src[2]['sigma_g2'])
 def price(u,v):
  assert 0<=u<=1 and 0<=v<=1
  a=[(1-u)*(1-v),u*(1-v),(1-u)*v,u*v]
  q=sum(M[i][j]*a[i]*a[j]for i in range(4)for j in range(4))
  inv=(root(q)+sum(x*y for x,y in zip(a,er))*root(1/floor))**2
  b=[F(1),u,v];di=sum(direct[i][j]*b[i]*b[j]for i in range(3)for j in range(3))
  # exact direct sum, no additional grid needed except final display
  return u*trial_o+v*trial_e+(di+inv)/(4*k*d)
 odd,even,tot,error=price(1,0),price(0,1),price(1,1),price(0,0)
 assert all(x>0 for x in (odd,even,tot,error))
 # sharp scalar inequality |a|<=m: a²/m <= A a² + B(m-1)^2 with A>1, B=1/[4(A-1)]
 def overlap(A):
  B=1/(4*(A-1));m=max(A,B);u=A/m;v=B/m
  return m*price(u,v),A,B
 best=min(overlap(F(j,100))for j in range(101,1001))
 # old separate scalar bound, use old full density variance to compare
 old=F('.1807880010842570')
 old_static=min(old*max(F(j,100),1/(4*(F(j,100)-1))) for j in range(101,1001))
 z,A,B=best
 out=dict(scope='actual original physical centered static ±g sign posterior; projected Gaussian-density mass, not movie KL',odd_variance_upper=up(odd),even_variance_upper=up(even),total_variance_upper=up(tot),trial_error_variance_upper=up(error),trial_odd=up(trial_o),trial_even=up(trial_e),mixed_A=str(A),mixed_B=str(B),static_sign_posterior_second=up(z),full_path_forward_sign_posterior_second=up(z+F('.024216085512361')),separate_bound=up(odd+root(odd*even)),old_total_only_bound=up(old_static),error_roots=[up(x)for x in er],gram=[[str(x)for x in row]for row in M])
 print({a:v for a,v in out.items()if a!='gram'},flush=True)
 (here/'price.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
