"""One-dimensional smooth quartic drift weak expansion diagnostic; not actual full-state proof."""
import numpy as np,json
from scipy.special import roots_hermitenorm
from pathlib import Path
x=.7;Q=1.2
def B(z):return -1.1*z-.3*z**3
def D(z):return B(z)+Q*z
b=B(x);bp=-1.1-.9*x*x;bpp=-1.8*x;bppp=-1.8
# f=x, x², x³; use polynomial generator directly
from numpy.polynomial import Polynomial as P
L=lambda f:P([0,-1.1,0,-.3])*f.deriv()+f.deriv(2)
ps=[P([0]*i+[1])for i in [1,2,3,4]]
z,w=roots_hermitenorm(80);w=w/np.sqrt(2*np.pi)
rows=[]
for h in [.08,.04,.02,.01,.005,.0025]:
 a=np.exp(-Q*h);beta=-np.expm1(-Q*h)/Q;c=np.sqrt(-np.expm1(-2*Q*h)/Q)
 exact=np.array([f(x)+h*L(f)(x)+h*h/2*L(L(f))(x)for f in ps])
 row=[]
 for theta in [1.,.5]:
  y=a*x+c*z+beta*(1-theta)*D(x)
  for _ in range(100):
   rr=y-a*x-c*z-beta*((1-theta)*D(x)+theta*D(y));y-=rr/(1-beta*theta*(Q-1.1-.9*y*y))
  val=np.array([np.sum(w*f(y))for f in ps]);row.append(abs(val-exact).tolist())
 rows.append(dict(h=h,implicit=row[0],trapezoid=row[1]))
print(json.dumps(rows,indent=2));Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
