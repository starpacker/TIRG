"""Exact passive finite toy weak coefficient audit, no actual physics.
The Gaussian-shift MALA theorem uses T=quadratic variation; discrete toy logcosh normalization agrees to order ε²."""
from mh_augmented_direction_covariance import XS,gibbs,events,revscore,amp
import numpy as np,math,json,itertools
from pathlib import Path
HERE=Path(__file__).parent
pre=2;mid=2;L=2*pre+mid;stop=pre+mid
rows=[]
def rec(x,ev,p):
 if len(ev)<L:
  i=x[-1]
  for j,d,f,pr,t,s in events(i):rec(x+[j],ev+[(i,j,d,f,t,s)],p*pr)
  return
 Sf=Sr=0.;tf=[];tr=[]
 for i,(j,k,d,f,t,s) in enumerate(ev):
  tr0,_=revscore(j,k,d,f)
  if i<stop:Sf+=t;tf.append(amp(j))
  if i>=pre:Sr+=tr0;tr.append(amp(k if f else j))
 rows.append((p,tuple(int(XS[x[i]])for i in range(pre,stop+1)),Sf,Sr,tf,tr))
for i in range(5):rec([i],[],gibbs[i])
out=[]
for cam in ('A','B'):
 ks=[tuple(abs(k)for k in x[1])if cam=='A'else x[1] for x in rows];key={k:i for i,k in enumerate(sorted(set(ks)))}
 idx=np.array([key[k]for k in ks]);p=np.array([r[0]for r in rows],np.longdouble);Sf=np.array([r[2]for r in rows],np.longdouble);Sr=np.array([r[3]for r in rows],np.longdouble);tf=np.array([r[4]for r in rows],np.longdouble);tr=np.array([r[5]for r in rows],np.longdouble)
 def bins(w):
  a=np.zeros(len(key),np.longdouble);np.add.at(a,idx,p*w);return a
 base=bins(np.ones(len(p)));m1=bins(Sf-Sr);m2=bins(Sf**2-Sr**2-(tf*tf).sum(1)+(tr*tr).sum(1))
 coeff=float(np.sum((m2*m2 if cam=='A'else m1*m1)/base)/(8 if cam=='A'else 2))
 if cam=='A':assert np.max(abs(m1))<1e-12
 res=[]
 for ep0 in (.5,.2,.1,.05,.02,.01,.005):
  ep=np.longdouble(ep0);f=np.exp(-np.log(np.cosh(ep*tf)).sum(1));r=np.exp(-np.log(np.cosh(ep*tr)).sum(1))
  F=bins(f*(np.cosh(ep*Sf)if cam=='A'else np.exp(ep*Sf)));R=bins(r*(np.cosh(ep*Sr)if cam=='A'else np.exp(ep*Sr)))
  # Stable symmetric KL, exact reversal with exchangeable observation sequence.
  D=float(.5*np.sum((F-R)*np.log(F/R)));power=4 if cam=='A'else 2
  rt=D/ep0**power;res.append([ep0,D,rt,rt/coeff])
 print(cam,'coefficient',coeff,'ratios',res[-3:])
 out.append(dict(cam=cam,coefficient=coeff,levels=res,power=4 if cam=='A'else 2))
(HERE/'MH_AUGMENTED_WEAK_SELECTION_AUDIT.json').write_text(json.dumps(dict(scope='exact enumerated finite toy only; Gaussian-shift true MH selection rule derived analytically, no true physical coefficient claim',results=out),indent=2)+'\n')
