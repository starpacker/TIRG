from pathlib import Path
import sys,json,time
here=Path(__file__).resolve().parent
base=here.parent/'research053'
exec((base/'run.py').read_text().split('def main')[0])
from full import fft,ks
def calc(X):
 grad=(inv(1j*ks*X[:,None])**2).sum(1)
 x2=inv(X)**2
 axes=(-3,-2,-1)
 return cp.asnumpy(cp.stack([((inv(fft(grad-r*x2))-114+3.36*r)**2).mean(axis=axes)*1e-7 for r in (0,4)]+[grad.max(axis=axes)**.5,x2.max(axis=axes)**.5],1))
rows=[]
for j in range(96):
 old=np.load(base/f'block{j:03}.npz')
 g=np.random.default_rng(0)
 g.bit_generator.state=json.loads(old['before'].item())[0]
 ids=old['ids']
 for pos in range(0,int(old['total']),256):
  x=draw(g,256)
  ix=ids[(ids>=pos)&(ids<pos+256)]-pos
  if len(ix):rows.append(calc(cp.asarray(x[ix])))
 assert g.bit_generator.state==json.loads(old['after'].item())[0]
 if j%10==0:print(j,flush=True)
z=np.concatenate(rows)
assert z.shape==(393216,4)
np.save(here/'clocks.npy',z)
print(z.mean(0),z.max(0))
