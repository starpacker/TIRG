"""Directed optimization of Hölder exponents for actual centered residual 
split. All scores and norms are precomputed strict uppers."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
from math import nextafter,inf
import json
iv.dps=50
def I(x):
 x=F(x);return iv.mpf(x.numerator)/x.numerator*0+iv.mpf(x.numerator)/x.denominator if x else iv.mpf(0)
def up(x):return nextafter(float(x.b),inf)
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
r=read('MH_WEAK_B_FOURSTEP_QUADRATIC_MIXED_BOUND.json')
scores=read('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_MOMENT_GRID.json')
cs=list(map(F,('-.32214523903207487','.055769820959041455','-.9450461216465383')))
D=[1-F(1,1000)*(F(k)+F(17,10))for k in (9,18,45)]
def interp(l,h,z): # z=1/p∈[1/4,1/2]
 a=4*z-1
 assert 0<=a<=1
 return I(l)**I(a)*I(h)**I(1-a)
out={}
for name,score in [('J','T'),('combined','TH')]:
 m={};details={}
 for a,b in (('bulk','bulk'),('bulk','rest'),('rest','bulk'),('rest','rest')):
  costs=[];opts=[]
  for l,R in enumerate(r['rows']):
   A,B=R['a'],R['b'];dm=I(abs(cs[l])*(2+D[(l+1)%3]*D[(l+2)%3]+D[l]))
   # directed direct and wedge Holder with inverse exponent grid
   best=iv.mpf('+inf');opt=None
   for t in scores:
    p=t['p'];span=1-F(1,p);lo=max(F(1,4),span-F(1,2));hi=min(F(1,2),span-F(1,4))
    for j in range(101):
     z=lo+(hi-lo)*F(j,100);w=span-z;T=I(t[score])
     a0=interp(A[a+'_L2'],A[a+'_L4'],z);b0=interp(B[b+'_L2'],B[b+'_L4'],w)
     direct=T*a0*b0
     # wedge orientation can optimize both terms separately; delta L2 from 
     # Dirichlet; delta L4 from exact bulk proposal or ≤2*rest L4. K prop
     # may not preserve delta L4 so use universally ≤2 norm even for bulk.
     Ad2=iv.sqrt(I(2))*I(A[a+'_sqrt_D']);Bd2=iv.sqrt(I(2))*I(B[b+'_sqrt_D'])
     def mixd(z,l2,h4):
      theta=4*z-1
      return l2**I(theta)*(2*I(h4))**I(1-theta)
     dz=mixd(z,Ad2,A[a+'_L4']);dw=mixd(w,Bd2,B[b+'_L4'])
     wedge=T*(a0*dw+b0*dz)/2
     v=min(direct,wedge,key=lambda x:float(x.b))*dm
     if v.b<best.b:best=v;opt=[p,str(z),str(w),'direct' if direct.b<=wedge.b else 'wedge']
   costs.append(up(best));opts.append(opt)
  m[a+'_'+b]=up(sum(map(I,costs),I(0)));details[a+'_'+b]=dict(legs=costs,choices=opts)
 out[name]=dict(prices=m,details=details)
Path('MH_WEAK_B_FOURSTEP_QUADRATIC_HOLDERSCAN.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
