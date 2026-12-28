"""Source-only analytic Gaussian current direction on fixed polynomial basis."""
from static_projected_current_gram_diagnostic import setup,pack,S,ns,CAM
import physical_A_gaussian_static_second as a
from fractions import Fraction as F
from itertools import product
from numpy.polynomial.hermite import hermgauss
from pathlib import Path
import numpy as np,json
def getweak(f,h):
 w=a.Wsol(f,h);v=F(0)
 for k,terms in w.items():
  for x,c in terms.items():
   for z,d in a.V(k).items():v+=c*d*a.wp(x,z).get((),F(0))
 return v
out={}
for cam,n in ns.items():
 ids=[a.ix[tuple(np.sign(n[j])*np.array(k))]for j,k in enumerate(CAM[cam])];ks=abs(np.array(n));ell=[]
 for j in range(3):
  h=tuple([ids[j]]*int(ks[j]));f=tuple(sorted(sum(([ids[i]]*int(ks[i])for i in range(3)if i!=j),[])))
  c=a.get(f,h)[0]if cam=='A'else getweak(f,h)
  ell.append(float(c)/np.prod(S**ks))
 for i,j in ((0,1),(0,2),(1,2)):
  f=tuple(sorted((ids[i],a.neg(ids[i]))));h=tuple(sorted((ids[j],a.neg(ids[j]))))
  ell.append(2*float(a.get(f,h)[0])/(S[i]**2*S[j]**2))
 op=setup(cam);k0=np.array([9,18,45]);var=np.repeat(1/(2*S*S*(k0+float(a.m))),2);q,w=hermgauss(4);ii=np.array(list(product(range(4),repeat=6)));Z=q[ii]*np.sqrt(2*var);weight=np.prod(w[ii],axis=1)/np.pi**3;vals=weight@pack(op['gram'],Z);G0=np.zeros((6,6))
 for k,(i,j)in enumerate(op['pairs']):G0[i,j]=G0[j,i]=vals[k]
 E=np.array(ell);rows=[]
 for sl in ([np.arange(6)]if cam=='A'else [np.arange(3),np.arange(3,6)]):
  m=E[sl];G=G0[np.ix_(sl,sl)];d=np.sqrt(np.maximum(np.diag(G),1e-20));w=np.linalg.solve(G/d[:,None]/d+.01*np.eye(len(sl)),m/d)/d
  rows.append(dict(ids=sl.tolist(),w=w.tolist(),gaussian_variational_coefficient=20*(2*w@m-w@G@w)))
 out[cam]=dict(ell=ell,Gram=G0.tolist(),dirs=rows)
 print(cam,ell,rows,flush=True)
Path('PROJECTED_CURRENT_SOURCE_DIRECTIONS.json').write_text(json.dumps(dict(scope='source-only R5 actual Gaussian physical weak direction, coefficient weights frozen before held-root evaluation; not true interacting',rows=out),indent=2)+'\n')
