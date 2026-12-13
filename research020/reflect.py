from pathlib import Path
import tempfile,sys,os,zipfile,hashlib
import numpy as np
from scipy.special import logsumexp
root=Path(__file__).resolve().parents[1]
tmp=tempfile.TemporaryDirectory()
with zipfile.ZipFile(next((root/'archive').glob('*Closeout*'))) as z:
 for name in ['src/'+s+'.py' for s in ['parity_reference','posterior_smoothing','bounded_finite_drive','direction_affine_controls','direction_affine_field','direction_paired_field']]+['CONFIG_PARITY_LONG_BURN_FOLLOWUP.json','CONFIG_MIXTURE.json','CONFIG_POSTERIOR.json','refresh_audit/projected_tree/FROZEN.npz','refresh_audit/NOISY_TAIL_PLAN.json','refresh_audit/direction_bridge/PAIR_PLAN.json','refresh_audit/direction_bridge/PLAN_FIELD.json']:
  z.extract(name,tmp.name)
sys.path.insert(0,tmp.name+'/src')
os.environ['TIRG_PARITY_CONFIG']='CONFIG_PARITY_LONG_BURN_FOLLOWUP.json'
from direction_paired_field import capture
from parity_reference import mix_front,dot,d
from posterior_smoothing import B,T,N,ix,FR
g=.02
import json
from direction_affine_field import load_capture
from parity_reference import gibbs,P
cfg=json.loads((P/'refresh_audit/NOISY_TAIL_PLAN.json').read_text())
rng=np.random.default_rng(cfg['anchor_seed'])
q,_=gibbs(np.random.default_rng(cfg['noise_seed']),96)
v=.01*np.mean(abs(q[(slice(None),*ix)])**2,axis=0)
draw=load_capture(g)
paths=[]; Y=[]
for _ in range(2):
 mixed,_,_=draw(rng,4)
 paths.append(mixed)
 z=mixed[3]
 Y.append(z+np.sqrt(v/2)*(rng.normal(size=z.shape)+1j*rng.normal(size=z.shape)))

base=np.load(root/'out/steady/anchor.npz')
for key,data in [('y',np.concatenate(Y)),('films',np.concatenate([p[3] for p in paths])),('stats',np.vstack([np.array(p[4]).T for p in paths])),('var',v)]:
 print('max abs',key,np.max(abs(base[key]-data)))
 assert np.max(abs(base[key]-data))<1e-10
 print(key,hashlib.sha256(data.tobytes()).hexdigest())
sign=np.array([1.,-1.])
for group,(X,Z,U,film,S) in enumerate(paths):
 raw=g*np.array(S)[::2,:,None]*sign-g*g*np.array(S)[1::2,:,None]/2
 out=raw.copy()
 events=[[] for _ in range(4)]
 counts=np.zeros((4,3),int)
 frames=[]
 for j in range(N):
  if j in FR:frames.append(X[(slice(None),*ix)])
  b,f,H=mix_front(X)
  e=np.sqrt(2*d)*Z[j]
  def proposal(e):
   y=X+d*b+e
   by,_,Hy=mix_front(y)
   back=X-y-d*by
   return y,H-Hy+(dot(e,e)-dot(back,back))/(4*d)
  y,a=proposal(e)
  take=U[j]<np.minimum(a,0)
  if not take.all():
   w=dot(e,f)
   er=e-2*(w/dot(f,f))[:,None,None,None]*f
   assert np.max(abs(dot(er,f)+w))<1e-10
   assert np.max(abs(dot(er,er)-dot(e,e)))<1e-12
   _,ar=proposal(er)
   for i in np.flatnonzero(~take):
    r,s=-np.expm1(np.minimum([a[i],ar[i]],0))
    assert r>0
    counts[i,int(j>=B)+int(j>=T)]+=1
    delta=g*w[i]*sign/2
    events[i].append((r,s,delta[0],j))
    corr=np.log((r+s*np.exp(-2*delta))/(r+s))
    for k,active in enumerate((j<T,j>=B)):
     if active:out[k,i]+=corr
  X=np.where(take[:,None,None,None],y,X)
 assert np.max(abs(np.stack(frames,axis=1)-film))<1e-11
 def get(l):
  f,r=logsumexp(l,axis=-1)
  return np.tanh((f-r)/2)

 for i in range(4):
  num=den=second=kl=0.
  for mask in range(1<<len(events[i])):
   prob=1.
   scores=g*np.array([S[0][i],S[2][i]])
   for bit,(r,s,dx,j) in enumerate(events[i]):
    flip=(mask>>bit)&1
    prob*=(s if flip else r)/(r+s)
    if flip:scores-=2*dx*np.array([j<T,j>=B])
   F,R=np.exp(-g*g*np.array([S[1][i],S[3][i]])/2)*np.cosh(scores)
   mass=prob*(F+R)/2
   t=(F-R)/(F+R)
   den+=mass;num+=mass*t;second+=mass*t*t;kl+=mass*t*np.log(F/R)
  x=num/den
  assert abs(x-get(out)[i])<1e-13
  assert abs(den-np.exp(out[:,i]).sum()/4)<1e-12
  gain=second/den-x*x
  drop=kl/den-2*x*np.arctanh(x)
  assert drop>=2*gain-1e-13 and gain>=-1e-13
  print(group*4+i,*counts[i],get(raw)[i],x,gain,drop)
