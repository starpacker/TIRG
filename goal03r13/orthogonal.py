"""Use orthogonality of the work to Gaussian means and linear powers."""
from powers import *
H=F('13.2')
h=H/50
c=1-H*F('1.529')/50-F('.0486')/F('.9')
E=F('15.552')*gamma_tail(H)/F('.1')
V=sum(1/(i+r) for i in K.values() if i)
A=sum(i/(i+r) for i in K.values())
L=sum(1/(i*(i+r)) for i in K.values() if i)
s0=b*b+1/r
# The two low-order work prices include all constant and linear terms.
e0=A/50-b*(1+(V+1/r)/2)-b**3/6
e1=r-1-(V+1/r+b*b)/2
eps0=up(e0*e0+e1*e1/r)
eps1=up(L*e1*e1)
def bound(s0,s1,p,q,base=F(),u=F('.2125'),v=F('.3662')):
 def value(l):
  a=l-p;g=c*l-q
  w=l*h
  det=a*g-w*w
  if a<=0 or det<=0:return F(10**6)
  z=l*eps0+up((l*u)**2+4*s0)
  t=l*eps1+up((l*v)**2+4*s1)
  return base+l*E+(g*z*z+2*w*z*t+a*t*t)/(4*det)
 # float proposals, final coefficients and selected inequalities are rational
 from math import sqrt
 def cost(l):
  a=l-float(p);g=float(c)*l-float(q);w=float(h)*l
  det=a*g-w*w
  if a<=0 or det<=0:return 1e6
  z=l*float(eps0)+sqrt((l*float(u))**2+4*float(s0))
  t=l*float(eps1)+sqrt((l*float(v))**2+4*float(s1))
  return l*float(E)+(g*z*z+2*w*z*t+a*t*t)/(4*det)
 x=min([2**(k/32) for k in range(-500,230)],key=cost)
 l=F(round(x*10**6),10**6)
 return value(l),l
def upper():
 raw,z,_=force(r,b,tables())
 assert z[0]<F('.2125')**2 and z[1]<F('.3662')**2
 for tag,terms in [('x2',(s0,0,1,0,s0)),('Y2',(0,L,0,F(1,9),V)),('total',(s0,L,1,F(1,9),s0+V)),('mean',(F(1,4),0,0,0,b)),('gradient',(0,A,0,1,A)),('inverse gradient',(0,A,0,0,-A))]:
  u,l=bound(*terms)
  print(tag,float(u),'multiplier',float(l))
 print('shell power')
 for k in sorted(set(K.values())-{0}):
  n=list(K.values()).count(k)
  if k==81:n=6
  out,l=bound(0,1/(n*k*(k+r)),0,F(1,n*k),1/(k+r))
  print(k,float(out),float(l))
if __name__=='__main__':upper()
