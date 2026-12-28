"""Bound complete bulk×rho nonlinear U via signed harmonic P0×N, common Wick
linear split of nonlinear bulk and U, residual W3 products, and small coefficient difference.
"""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
from math import nextafter,inf
import json
iv.dps=50
def I(x):
 x=F(x);return iv.mpf(x.numerator)/x.denominator
def up(x):return nextafter(float(x.b),inf)
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
P='MH_WEAK_B_FOURSTEP_'
rho=read(P+'RHO_MOMENTS.json');score=read(P+'QUADRATIC_SCORE_BOUND.json');grid=read(P+'QUADRATIC_SCORE_MOMENT_GRID.json')
w3=read(P+'QUADRATIC_GATE_NN_WICK_SPLIT.json')['rows'];nn=read(P+'QUADRATIC_GATE_NN_BOUND.json')['rows']
ll=read(P+'QUADRATIC_NN_LINEAR_GATE.json')['rows'];llt=read(P+'QUADRATIC_NN_LINEAR_TWIN.json')['rows'];lm=read(P+'QUADRATIC_NN_LINEAR_MIXED_ACTUAL.json')
base={r['weight']:r for r in ll if r['full']};tt=[r for r in llt if r['full']][0]
cs=list(map(F,('-.32214523903207487','.055769820959041455','-.9450461216465383')))
D=[1-F(1,1000)*(F(k)+F(17,10))for k in (9,18,45)];d0=[1-F(1,1000)*(k+1)for k in (9,18,45)]
def interp(p,z,which):
 a=4*z-1
 return I(p[which+'_L2'])**I(a)*I(p[which+'_L4'])**I(1-a)
def generic(name,Akey,Bkey,Awhich,Bwhich,R,fac0):
 scorekey='T'if name=='J'else 'TH';tot=I(0)
 for l,row in enumerate(R):
  A,B=row[Akey],row[Bkey];fac=I(abs(cs[l])*(2+D[(l+1)%3]*D[(l+2)%3]+D[l]))*I(fac0(l));best=iv.mpf('+inf')
  for t in grid:
   p=t['p'];span=1-F(1,p);lo=max(F(1,4),span-F(1,2));hi=min(F(1,2),span-F(1,4))
   for j in range(101):
    z=lo+(hi-lo)*F(j,100);w=span-z;v=I(t[scorekey])*interp(A,z,Awhich)*interp(B,w,Bwhich)
    if v.b<best.b:best=v
  tot+=fac*best
 return tot
out={}
for name,key in [('J','T_L4'),('combined','combined_T_L4')]:
 fac=I(score[key])*I(rho['rho_L4']);phi=I(F(955,1000))
 def one_rho(b,o,t):return fac*(o+2*iv.sqrt(b*b+t*t))
 ll0=one_rho(I(base['base']['actual_poly_L2']),I(base['outer']['actual_poly_L2']),I(tt['actual_poly_L2']))
 lm0=one_rho(I(lm['base']['L2']),I(lm['outer']['L2']),I(lm['twin']['L2']))
 lin=phi*(3*ll0+lm0)
 raw=generic(name,'a_N','b_N','U','rhoU',w3,lambda l:F(955,1000))+generic(name,'a_N','b_N','rhoU','U',w3,lambda l:F(955,1000))
 # E_a=P_a^N−(r0−1)U_a^N=h(d0−D)xN, coefficientwise positive, norm ratio bounded by .0007/min(d0_p,d0_q).
 err=generic(name,'a_N','b_N','U','rhoU',nn,lambda l:F(7,10000)/min(d0[(l+1)%3],d0[(l+2)%3]))
 p0=I(read(P+'QUADRATIC_BULK0_N_ACTUAL.json')['prices'][name]['sum'])
 out[name]=dict(harmonic_bulk=up(p0),signed_N_linear=up(lin),W3_W3=up(raw),coefficient_difference=up(err),sum=up(p0+lin+raw+err))
res=dict(scope='both actual P×rho nonlinear U directions; signed orbit and exact K twins when possible, remaining W3×W3 generic; no gate change',prices=out)
Path(P+'QUADRATIC_BULKN_N_ACTUAL.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
