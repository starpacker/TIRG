"""Exact reduction of A's weak second score to central state path with holds integrated.
Independent finite ring toy; physical original MH algebra given in report."""
from mh_augmented_direction_covariance import *
chi=.14*XS+.07*XS**3; ss=np.array([amp(i)**2 for i in range(5)])
N=len(XS);K=np.zeros((N,N));B=K.copy();C=K.copy();hold_t=np.zeros(N)
for x in range(N):
 for y,d,acc,pr,t,s in events(x):
  K[x,y]+=pr;B[x,y]+=pr*t;C[x,y]+=pr*(t*t-ss[x])
  if not acc:hold_t[x]+=pr*t
for x in range(N):
 assert abs(hold_t[x]+sum(pr*t for y,d,acc,pr,t,s in events(x)if acc))<1e-14
 if K[x,x]>0:hold_t[x]/=K[x,x]
adj=lambda m:(m.T*gibbs[None,:])/gibbs[:,None]
h=np.zeros(N);g=h.copy()
for n in range(48):g=K@g+2*adj(B)@h+adj(C)@np.ones(N);h=K@h+adj(B)@np.ones(N)
k=h-chi;l=g-2*chi*h+chi*chi-ss
paths={}
def rec(states,ev,p):
 x=states[-1]
 if len(ev)<4:
  for y,d,acc,pr,t,s in events(x):rec(states+[y],ev+[(x,y,d,acc,t)],p*pr)
  return
 x0,xm=states[0],states[-1];Sf=Sr=Tf=Tr=0;rs=0
 for x,y,d,acc,t in ev:
  tr,_=revscore(x,y,d,acc);Sf+=t;Sr+=tr;Tf+=ss[x];Tr+=ss[y if acc else x]
  if acc:rs+=t-tr-(chi[y]-chi[x])
 raw=g[x0]-g[xm]+2*(h[x0]*Sf-h[xm]*Sr)+Sf*Sf-Sr*Sr-(Tf-Tr)
 U=.5*(Sf+Sr+chi[x0]+chi[xm]);V=rs/2
 cen=l[x0]-l[xm]+2*U*(k[x0]-k[xm]+2*V)+2*V*(k[x0]+k[xm])
 assert abs(raw-cen)<1e-12
 key=tuple(states);z=paths.get(key,np.zeros(2));paths[key]=z+p*np.array([1,raw])
for x in range(N):rec([x],[],gibbs[x])
errs=[];obs={}
for path,(p,dtotal) in paths.items():
 x0,xm=path[0],path[-1];Sf=Sr=rs=0
 for x,y in zip(path,path[1:]):
  if x==y:tf=tr=hold_t[x]
  else:
   d=next(d for z,d,acc,pr,t,s in events(x) if z==y and acc)
   tf=d*amp(x);tr=-d*amp(y);rs+=tf-tr-(chi[y]-chi[x])
  Sf+=tf;Sr+=tr
 U=(Sf+Sr+chi[x0]+chi[xm])/2;V=rs/2
 z=l[x0]-l[xm]+2*U*(k[x0]-k[xm]+2*V)+2*V*(k[x0]+k[xm])
 errs.append(abs(z-dtotal/p));key=tuple(abs(XS[x])for x in path);obs[key]=obs.get(key,np.zeros(3))+p*np.array([1,z,dtotal/p])
oe=max(abs(v[1]-v[2])/v[0] for v in obs.values())
assert max(errs)<1e-12 and oe<1e-12
coef=sum(v[1]**2/v[0] for v in obs.values())/8
out=dict(scope='independent full-state and observation enumeration toy; no physical acquisition',state_paths=len(paths),camera_movies=len(obs),state_path_conditional_error=max(errs),camera_conditional_error=oe,weak_A_fourth_order_coefficient=coef,hold_scores=hold_t.tolist())
(HERE/'MH_PREPARATION_CAMERA_CENTERING_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
