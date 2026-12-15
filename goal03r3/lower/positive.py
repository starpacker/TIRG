"""Strengthening the three-shell obstruction to a positive probability measure."""
from math import comb
from cert import F,rr
from mpmath import iv
def run():
 c=F('.48')
 beta=6
 # t=k+s/(1+s), 0<=k<12, s>=0.
 vals=[]
 for k in range(12):
  for j in range(4):
   gap=0
   for i,x in enumerate([288,-12-288*c,24,-1]):
    for l in range(max(0,j-3+i),min(i,j)+1):
     gap+=x*comb(i,l)*comb(3-i,j-l)*k**(i-l)*(k+1)**l
   vals.append(gap)
 assert min(vals)>0 and F(beta,12)>=c
 y=F('.2547')
 slack=(beta-12*c)*F('.00912')
 bound=c*y-slack
 assert slack>=0 and bound>0
 ratio=rr(F('.0684'))*iv.sqrt(rr(y))/rr(bound)
 print('lowest coefficient, directional L1 floor, maximum tilt',min(vals),float(bound),ratio)
 assert ratio<iv.mpf('.288')
if __name__=='__main__':run()
