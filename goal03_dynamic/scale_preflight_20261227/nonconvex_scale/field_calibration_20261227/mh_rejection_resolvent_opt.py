"""Optimize existing rejection-aware dual certificate on deterministic Gaussian
interval bands. Candidate search floating only; rigorous atom.check verification
and rational source costs performed separately.
"""
from pathlib import Path
import sys,numpy as np
from scipy.special import ndtr
from scipy.optimize import differential_evolution, minimize_scalar
from fractions import Fraction as F
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve();ap=root/'input/input/input/input/src'
sys.path.insert(0,str(ap));import atom
# Parameterize exact extremizing rejection intervals: all attainable mass/mean
# lower conditional variance. Add limiting half-lines and all r>=.5 coarse.
g=np.r_[-10.,np.linspace(-5.,5.,281),10.]
l,u=np.meshgrid(g,g,indexing='ij');mu0=ndtr(u)-ndtr(l)
p=lambda x:np.exp(-x*x/2)/np.sqrt(2*np.pi)
Z0=p(l)-p(u)
valid=(u>l)&(mu0>1e-10)&(mu0<=.5)&(Z0>=0)
r=mu0[valid];mu=Z0[valid]/r
w=np.maximum(0.,r+l[valid]*p(l[valid])-u[valid]*p(u[valid])-r*mu**2)
beta=np.minimum(1.,r*mu**2/(1-r))
# exact min variance interval param; restrict feasible and add limits
r=np.r_[r,0.,.5];w=np.r_[w,0.,0.];beta=np.r_[beta,0.,1.]
z=np.maximum(0.,1-w-beta);k=4/(5-4*w)-.8
rt=np.sqrt(beta*z)
prices=atom.loadfile('../base/inputs/prices.json','09e35e4e384149a466651ab7524b882644105c50')['rows'][1]
src=atom.loadfile('checked.json','252f6b31c6d64e25ab1842a6b9f272beb2c611ac')['A_affine']
joint=atom.loadfile('../base/inputs/joint.json','be576ad8a82e25e713acaa89de7f307b89462c60')
a,b=map(float,[prices['projection'],prices['complement']]);L,R=map(lambda k:float(src[k])*1e6,['linear','higher'])
A,B,H=.492891297104,5.187507928026,float(joint['support']['history'])*1e6
def mreq(d,n,g):
 h=1/(d+(1-d)*r);ell=np.maximum(0.,n-g*k)
 x=h+ell*beta;y=1+ell*z
 return max(1/d,1+n,float(np.max((x+y)/2+np.sqrt(((x-y)/2)**2+ell**2*rt**2))))
def score(d,n,g,m):
 C=A+d*B+H/g
 def obj(p):
  j=a*p;jj=b*(1-p)
  return (np.sqrt(L*j)+np.sqrt(R*jj)+np.sqrt(C*((m-n+g/5)*j+(m+g)*jj)))**2
 s=minimize_scalar(lambda p:-obj(p),bounds=(0,1),method='bounded')
 return -s.fun + float(prices['affine_micro']),s.x
def objective(x):
 d,n,g=x;m=mreq(d,n,g)
 return score(d,n,g,m)[0]
print('old m grid',mreq(.65,.3434,10.02),'cost',score(.65,.3434,10.02,1.613),flush=True)
sol=differential_evolution(objective,[(.45,.95),(.02,1.5),(3,25)],seed=6,popsize=12,maxiter=45,tol=1e-8,polish=True)
d,n,g=sol.x;m=mreq(d,n,g);print('opt continuous',d,n,g,m,score(d,n,g,m),flush=True)
# Grid-rounded fixed rational candidates: first try margin .002, then fallback.
d,n,g=round(d,5),round(n,5),round(g,5)
for slack in (.0003,.0008,.0015,.003,.005,.008):
 m=np.ceil((mreq(d,n,g)+slack)*1e5)/1e5
 print('candidate',d,n,g,m,'float score',score(d,n,g,m),flush=True)
 atom.d,atom.n,atom.g,atom.m=map(F,map(str,(d,n,g,m)))
 try:atom.check()
 except AssertionError as ex:
  print('FAIL rigorous boxes',str(ex)[:200],flush=True);continue
 print('CERTIFIED costs A B',atom.costs('A'),atom.costs('B'),float(atom.costs('A'))*1e6,float(atom.costs('B'))*1e6,flush=True)
 break
else:print('NO CERTIFIED IMPROVEMENT')
