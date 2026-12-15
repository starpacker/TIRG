"""Stein integration of the even acceptance difference at finite drive."""
from gain import sh,h,w,sqrt,R,base,exact_xf,iv
from cert import F,rr,run,positive,scale
from itertools import product
from pathlib import Path
import numpy as np
def center(i,d):
 P4,A2,fixed=base(i,d)
 f=sh.Drive(0)
 D=sh.D
 f2=R(next(f.f[t] for t in sh.P if sh.K[t]==i))/(10000*D**2)
 drive=lambda p:R('1.875')**(R(2)/p)*sqrt(f2)*sh.hc(2,p)
 g8=sqrt(7*(i+1+R('4.168')*sh.hc(1,8)**2/2))
 P2=h**2*drive(4)**2
 A4=2*h*(exact_xf(i)*sh.hc(3,4)/(sqrt(R('1.875'))*d)+h*g8*drive(8)+sqrt(w/R(d))*sh.hc(1,4)*drive(4))
 C4=P4+A4+P2
 AT=A2+2*P2
 # C_theta = C + theta A + (theta^2 - 1) P(delta)
 # CS+A squares combine by Gaussian integration by parts.
 clock=sqrt(R('.001771')**2+R('.0000002413'))
 ub=sqrt(2*clock*C4**2+5*AT**2+8*P2*C4)
 val=R('.00182')*ub/2+fixed
 print(i,'Stein C4,AT,P2,ub,price micro',*[float(x.b) for x in (C4,AT,P2,ub,val*10**6)])
 a=F(int(float((val*10**6).b)*10**5)+1,10**5)
 assert val*10**6<rr(a)
 return a
def allcost():
 data=np.load(Path(__file__).with_name("static.npz"))['base']
 assert data.shape==(24576,3,8)
 single,lo,dg,edges=run(data)
 costs=[center(i,d)/s for i,d,s in zip((9,18,45),(6,12,24),scale)]
 print("single ratios",*[float((rr(c)/sqrt(rr(m))).b) for c,m in zip(costs,single)])
 def test(b):
  for v in product((-1,1),repeat=3):
   x,y,z=[s*c/b for s,c in zip(v,costs)]
   diag=[v-a*a for v,a in zip(dg,(x,y,z))]
   for a,c,d in product(*edges):
    if not positive(diag,(a-x*y,c-x*z,d-y*z),F(0)):return False
  return True
 a,hi=0,6000
 assert test(F(hi,10000))
 while hi-a>1:
  m=(a+hi)//2
  if test(F(m,10000)):hi=m
  else:a=m
 print("all ratios below",hi/10000)
 assert hi<=684 and rr(costs[2])/sqrt(rr(single[2]))<R('.0368')
 return costs
if __name__=='__main__':allcost()
