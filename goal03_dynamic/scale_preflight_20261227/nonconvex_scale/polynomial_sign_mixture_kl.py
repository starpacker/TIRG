"""Global difference-sensitive polynomial upper for equal two-sign unit Gaussian mixtures.
No likelihood ratio tails/exp needed. Exact 1D Gaussian quadrature checks."""
import numpy as np,json
from scipy.special import roots_hermitenorm
from pathlib import Path
def upper(e,u,v):
    e=np.asarray(e);u=np.asarray(u);v=np.asarray(v);out=[]
    for sign in [1.,-1.]:
        V=sign*v;w=V-u
        A=np.sum(u*u,axis=-1);B=np.sum(w*w,axis=-1);C=np.sum(u*w,axis=-1);E=np.sum(V*e,axis=-1)
        Ea2q2=B*(A*A+A)+C*C*(A*A+5*A+2)+E*E*(A*A+A)
        Eaq3=C**3*(A+3)+3*C*B*(A+1)+3*E*E*C*(A+1)
        Eq4=C**4+6*C*C*B+3*B*B+6*E*E*(C*C+B)+E**4
        e2=np.sum(e*e,axis=-1)
        poly=.5*(e2-C*C-E*E)+.5*Ea2q2+Eaq3/3+Eq4/12
        fall=.5*(e2+B)
        out.append(np.stack([poly,fall],axis=-1))
    out=np.stack(out,axis=-1)
    return np.min(out,axis=(-2,-1)),out
def test():
 z,w=roots_hermitenorm(120);w/=np.sqrt(2*np.pi);rows=[]
 for a in [.2,.05,.01,.003,1.,3.]:
  e=.5*a*a;u=.7*a;v=.45*a
  density=lambda x,d:np.logaddexp(-.5*(x-d)**2,-.5*(x+d)**2)-np.log(2)
  I=0.
  for sign in [-1,1]:
    x=z+e+sign*u;I+=.5*np.sum(w*(density(x-e,u)-density(x,v)))
  U,_=upper([e],[u],[v]);assert I<=U+1e-12
  rows.append(dict(a=a,e=e,u=u,v=v,KL=float(I),bound=float(U),ratio=float(U/I)))
 rng=np.random.default_rng(202612270607)
 for i in range(100):
  e,u=rng.normal(size=(2,5));b,_=upper(e,u,u);assert b>=0
  b,_=upper(np.zeros(5),u,u);assert b==0
 print(rows);Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':test()
