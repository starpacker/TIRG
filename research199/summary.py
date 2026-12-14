from pathlib import Path
import numpy as np,json
from decimal import Decimal as D,getcontext
getcontext().prec=50
here=Path(__file__).resolve().parent
root=here.parent
def collect():
 for j in range(96):
  path=here/f'extra{j:03}.npz'
  src=root/'research051'/path.name
  if not path.exists() and src.exists():
   assert src.resolve().parent==root/'research051'
   with np.load(src) as a:assert a['vals'].shape==(len(a['rows']),64)
   src.rename(path)
def scores():
 z=[]
 for j in range(96):
  old=np.load(root/'research053'/f'block{j:03}.npz')
  b=np.random.default_rng(0)
  b.bit_generator.state=json.loads(old['before'].item())[2]
  u=old['probs']
  r=b.random(4096)
  a=np.load(root/'research161'/f'extra{j:03}.npz')
  new=np.load(root/'research176'/f'extra{j:03}.npz')
  I=np.r_[old['select'],a['rows'],new['rows']]
  q=np.argsort(I)
  I=I[q]
  assert np.array_equal(I,np.flatnonzero(r<8*u))
  C=np.vstack([old['vals'],a['vals'],new['vals']])[q]
  wide=np.load(here/f'extra{j:03}.npz')
  assert np.array_equal(I,wide['rows'])
  score=lambda v:np.maximum.accumulate(v,axis=1).mean(1)
  y=np.minimum(score(C),score(wide['vals']))
  s=np.minimum(1,y/((5/12)*np.minimum(1,8*u[I])))
  assert np.isfinite(s).all() and np.min(s)>=0
  z.extend(s)
 return z
if __name__=='__main__':
 collect()
 z=scores()
 assert len(z)==83397
 print(len(z),np.max(z),np.sum(z)*5/12/393216)
 L=sum((1-D(float(i))).ln() for i in z)
 print((1-((L-D(1000).ln())/393216).exp())*5/12)
