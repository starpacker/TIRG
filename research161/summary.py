from pathlib import Path
import numpy as np,json
from decimal import Decimal as D,getcontext
getcontext().prec=50
here=Path(__file__).resolve().parent
base=here.parent/'research053'
def scores(n):
 z=[]
 for j in range(n):
  old=np.load(base/f'block{j:03}.npz')
  b=np.random.default_rng(0)
  b.bit_generator.state=json.loads(old['before'].item())[2]
  u=old['probs']
  r=b.random(4096)
  new=np.load(here/f'extra{j:03}.npz')
  I=np.r_[old['select'],new['rows']]
  assert np.array_equal(np.sort(I),np.flatnonzero(r<4*u))
  C=np.vstack([old['vals'],new['vals']])
  a=np.maximum.accumulate(C,axis=1).mean(1)
  s=np.minimum(1,a/((2/3)*np.minimum(1,4*u[I])))
  assert np.isfinite(s).all() and np.min(s)>=0
  z.extend(s)
 return z
def bound(z,n,alpha=".98"):
 eta=D(alpha)
 L=sum((1-eta*D(float(i))).ln() for i in z)
 U=(1-((L-D(4800).ln())/n).exp())/eta
 return L,U*2/3
if __name__=='__main__':
 z=scores(96)
 print(len(z),np.max(z),np.sum(z)*2/3/393216)
 for eta in (".90",".98","1"):print(eta,*bound(z,393216,eta))
