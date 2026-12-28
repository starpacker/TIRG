"""Exact coefficient in lag tau, not physical integration. Independent source OU triad and zero channels."""
from fractions import Fraction as F
from math import factorial
from itertools import product
from pathlib import Path
import json
N=4

def expc(a,d):return (-a)**d/factorial(d)
def I1c(a,b,d):return F(0)if d<1 else (-1)**(d-1)*sum(a**i*b**(d-1-i)for i in range(d))/factorial(d)
def I2c(a,b,c,d):return F(0)if d<2 else (-1)**(d-2)*sum(a**i*b**j*c**(d-2-i-j)for i in range(d-1)for j in range(d-1-i))/factorial(d)
def nonzero(m,Ke,a,d):
 qb,qc,qe=[F(K)+m for K in (18,45,Ke)];sb,sc,se=1/qb,1/qc,1/qe;Q=qb+qc+qe;Ab,Ac=2*qb,2*qc;S=sb*sc*se;x,y,z=a
 m1=4*S*(qb*x+qc*y+qe*z)/Q;m2=m1*(x*sc+y*sb)/(qb+qc)
 return (expc(Ac,d)-expc(Ab,d))*m2+2*m1*(I1c(Ac,Q,d)*(y*sb)-I1c(Ab,Q,d)*(x*sc))+8*I2c(Ac,Q,Ab,d)*(y*(z*sc+y*se)*sb**2-x*(z*sb+x*se)*sc**2)
def zero(m,a,d):
 A_b,A_c,G_b,G_c=a;q0=m;qb=18+m;qc=45+m;s0,sb,sc=1/q0,1/qb,1/qc;ab,ac=2*qb,2*qc
 mb=(2*G_b*sb**2+4*A_b*s0*sb)/(q0+ab);mc=(2*G_c*sc**2+4*A_c*s0*sc)/(q0+ac);mu2=4*(A_b*sb*mc+A_c*sc*mb)/(ab+ac)
 return (expc(ac,d)-expc(ab,d))*mu2+4*(I1c(ac,q0,d)*(A_c*sc*mb)-I1c(ab,q0,d)*(A_b*sb*mc))+8*I2c(ac,q0,ab,d)*(A_c*G_b*sc*sb**2-A_b*G_c*sb*sc**2)
def full(m,R,d,J,L,C=F(0)):
 t=F(0)
 for Ke in (9,117):
  if Ke>9*R*R: continue
  Ks=(18,45,Ke);S=sum(Ks)
  t+=nonzero(m,Ke,[J*(k-S)+L*F(S,2)+C for k in Ks],d)
 t+=zero(m,[J*(-18)+L*18+C,J*(-45)+L*45+C,J*(-36)+L*18+C,J*(-90)+L*45+C],d)
 return t
out={}
for m in [F('2.974'),F('2.9078145815721927')]:
 out[str(m)]={}
 for R in (3,4):
  rows=[]
  for d in range(1,N+1):
   a=full(m,R,d,1,0);b0=full(m,R,d,0,1);c0=full(m,R,d,0,0,F(-1,2))
   assert b0==c0==0
   b=full(m,R,d,1,1)-a;c=full(m,R,d,1,0,F(-1,2))-a
   rows.append([a,b,c])
  a1,b1,c1=rows[0];a2,b2,c2=rows[1];a3,b3,c3=rows[2]
  assert a1 and b1
  slope_cancel=-a1/b1
  curv_res=a2+b2*slope_cancel
  det=b1*c2-b2*c1
  assert det
  L=(-a1*c2+a2*c1)/det;C=(-b1*a2+b2*a1)/det
  third_res=a3+b3*L+c3*C
  out[str(m)][str(R)]={"coefficients":[list(map(str,row))for row in rows],"slope_cancel_lambda":str(slope_cancel),"second_after_slope_cancel":str(curv_res),"two_gradient_slope_curvature_cancel":[str(L),str(C)],"third_after_two_cancel":str(third_res),"decimal":{"slope":[float(x)for x in rows[0]],"second_after_slope_cancel":float(curv_res),"third_after_two_cancel":float(third_res)}}
  print(m,R,'slopes',out[str(m)][str(R)]["decimal"]["slope"],'curv_after',float(curv_res),'3rd_after',float(third_res))
Path(__file__).with_name('LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
