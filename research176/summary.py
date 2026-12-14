from pathlib import Path
import numpy as np,json
from decimal import Decimal as D,getcontext
getcontext().prec=50
here=Path(__file__).resolve().parent
base=here.parent/'research053'
def scores():
 z=[]
 for j in range(96):
  old=np.load(base/f'block{j:03}.npz')
  b=np.random.default_rng(0)
  b.bit_generator.state=json.loads(old['before'].item())[2]
  u=old['probs']
  r=b.random(4096)
  a=np.load(here.parent/'research161'/f'extra{j:03}.npz')
  new=np.load(here/f'extra{j:03}.npz')
  I=np.r_[old['select'],a['rows'],new['rows']]
  assert np.array_equal(np.sort(I),np.flatnonzero(r<8*u))
  C=np.vstack([old['vals'],a['vals'],new['vals']])
  y=np.maximum.accumulate(C,axis=1).mean(1)
  s=np.minimum(1,y/((1/3)*np.minimum(1,8*u[I])))
  assert np.isfinite(s).all() and np.min(s)>=0
  z.extend(s)
 return z
z=scores()
print(len(z),np.max(z),np.sum(z)/3/393216)
for eta in map(D,['.90','.98','1']):
 L=sum((1-eta*D(float(i))).ln() for i in z)
 U=(1-((L-D(4800).ln())/393216).exp())/eta
 print(eta,L,U/3)
