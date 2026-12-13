from pathlib import Path
import numpy as np,time,json
from scipy.fft import irfftn
here=Path(__file__).resolve().parent
m=np.array(sorted([tuple(v) for v in np.ndindex(7,7,7)]))-3
m=m[(m*m).sum(1)<=9]
m=m[(m@np.array([1,10,100]))>0]
assert len(m)==61
rng=[np.random.default_rng(i) for i in (521231,521232,521233)]
g,a,b=rng
def sample(n):
 x=np.zeros((n,13,13,7),complex)
 z=g.standard_normal((n,123))
 x[:,0,0,0]=z[:,0]/np.sqrt(1.55)
 for i,(r,s,t) in enumerate(m):
  c=(z[:,2*i+1]+1j*z[:,2*i+2])/(2*(9*(r*r+s*s+t*t)+1.55))**.5
  x[:,r,s,t]=c
  if t==0:x[:,-r,-s,0]=c.conj()
 return x
def check(j):
 target=here/('block%03d.npz'%j)
 for _ in range(900):
  if target.exists():break
  time.sleep(2)
 with np.load(target) as d:
  assert json.loads(d['before'].item())==[r.bit_generator.state for r in rng]
  ids=[]
  margin=1e10
  selected=[]
  want=d['ids'][d['select'][[0,-1,int(np.argmax(d['score']))]]]
  found={}
  for base in range(0,int(d['total']),512):
   n=min(512,int(d['total'])-base)
   x=sample(n)
   idx=np.arange(-3,4)
   xx=np.zeros((n,14,14,8),complex)
   xx[:,idx[:,None],idx,:4]=x[:,idx[:,None],idx,:4]
   y=irfftn(xx,s=(14,14,14),axes=(-3,-2,-1),norm='forward',workers=3)
   square=y*y
   H=np.mean(square*square,axis=(1,2,3))/24-1.65*np.mean(square,axis=(1,2,3))/12+1.65**2/24
   diff=np.log(a.random(n))+H
   margin=min(margin,float(abs(diff).min()))
   ids.extend(np.flatnonzero(diff<0)+base)
   for key in want:
    if base<=key<base+n:found[key]=x[key-base].copy()
  assert (ids[:4096]==d['ids']).all()
  select=np.flatnonzero(b.random(4096)<d['probs'])
  assert np.array_equal(select,d['select'])
  assert json.loads(d['after'].item())==[r.bit_generator.state for r in rng]
  prefix=np.stack([np.max(d['vals'][:,:k],axis=1) for k in range(1,65)],axis=1)
  z=np.minimum(1,3*prefix.sum(1)/512/d['probs'][select])
  assert np.max(abs(z-d['score']))<1e-12
  print(j,margin,len(select),z.sum(),flush=True)
  return np.stack([found[k] for k in want])
if __name__=='__main__':
 fields=[check(j) for j in range(96)]
 np.save(here/'auditfields.npy',fields)
