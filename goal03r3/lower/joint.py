"""Weak odd equations over steps 48..64. Only auxiliary field data."""
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import numpy as np
from cert import rr,positive
from mpmath import iv
R=iv.mpf
def bound(y,kind):
 tau,guard=[(F('.018'),F('.09')),(F('.012'),F('.68'))][kind]
 n=len(y)
 vals=np.floor(y*2**26).astype(np.int64)
 assert np.max(abs(y))<200
 a=F(sum(map(int,vals)),2**26)
 b=F(sum(int(x)**2 for x in vals),2**52)
 e=F('1e-5')
 assert (F(int(min(vals)),2**26)-e)*tau>=-guard
 p=((a-n*e)-tau*(b-2*e*a+n*e*e)/(2*(1-guard))-11/tau)/n
 return p/(F('1.313') if p>=0 else F('1.27615'))
def matrix():
 z=np.load(Path(__file__).with_name("joint.npz"))['base']
 assert z.shape==(8192,10)
 V=np.column_stack([(z[:,4]+z[:,5])/7,z[:,8:10]])
 b=z[:,2]/7
 f=10/(10+z[:,3]/49)
 neg=9*f*b*b
 M=(.9*f[:,None,None]*V[:,None,:]*V[:,:,None]-neg[:,None,None]*np.diag([1.,0.,0.]))/(1+neg+.04*(V*V).sum(1))[:,None,None]
 Y=z[:,0,None,None]*M
 d=[bound(Y[:,j,j],0) for j in range(3)]
 d[0]-=F('.0912')
 p=[(bound(Y[:,i,j],1),-bound(-Y[:,i,j],1)) for i,j in ((0,1),(0,2),(1,2))]
 print('sample matrix',Y.mean(0)/z[:,0].mean())
 print('diag',*map(float,d),'cross',[(float(a),float(b)) for a,b in p])
 assert all(a<b for a,b in p)
 assert all(positive(d,u,F(0)) for u in product(*p))
 return d,p
def invbound(d,p,g):
 x,y,z=d
 a,b,c=g
 def val(r,s,t):
  det=x*y*z+2*r*s*t-r*r*z-s*s*y-t*t*x
  return (a*a*(y*z-t*t)+b*b*(x*z-s*s)+c*c*(x*y-r*r)+2*a*b*(s*t-r*z)+2*a*c*(r*t-s*y)+2*b*c*(r*s-t*x))/det
 return max(val(*u) for u in product(*p))
def zero(d,p):
 e=F('1.2672')/7
 # Only the leading 2x2 minor needed.
 x,y,z=d
 r=max(map(abs,p[0]))
 def budget(a,b):return (y*a*a+x*b*b+2*a*b*r)/(x*y-r*r)
 def sb(a,b):return iv.sqrt(rr(budget(a,b)))
 g=iv.sqrt(1+R('4.168')/2)
 f=R('.02')*iv.sqrt(R(123)**2+2*123)
 h=R('.001')
 eta=iv.sqrt(R('.00912'))
 w=R('.002')
 delta=(h*(g+f)+eta*iv.sqrt(w))/R('.60')
 mu=(h*f+R('.00182')*iv.sqrt(w+h*h*g*g))/R('.60')
 rate=delta*sb(0,1)
 assert rate<1
 forcing=mu+delta*sb(e,0)
 zmax=R(16)/(2-rate)*forcing
 z=F(int(float(zmax.b)*10**5)+1,10**5)
 assert zmax<rr(z)
 print('zero mode delta, mu, rate, forcing, zmax, price',*[float(t.b) for t in (delta,mu,rate,forcing,zmax,sb(e,z))])
 assert sb(e,z)<R('.442')
def joint():
 d,p=matrix()
 zero(d,p)
 e=F('1.2672')/7
 for j in ((1,0,0),(0,1,0),(0,0,1),(e,0,0)):
  print('constraints',j,iv.sqrt(rr(invbound(d,p,j))))
if __name__=='__main__':joint()
