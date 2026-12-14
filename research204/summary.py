from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
s=(root/'research199/summary.py').read_text().split('def scores():')[1].split("if __name__")[0]
s=s.replace('wide=np.load(here/',"wide=np.load(root/'research199'/")
s=s.replace('  z.extend(s)',"""  u1=old['select']
  more=np.load(here/f'extra{j:03}.npz')
  assert np.array_equal(more['rows'],u1)
  loc=np.searchsorted(I,u1)
  assert np.array_equal(I[loc],u1)
  cap=5/12
  t=np.minimum(y[loc],cap*np.minimum(1,8*u[u1]))
  gain=np.maximum(0,t-score(more['vals']))
  assert (u[u1]>0).all()
  s[loc]-=gain/(cap*u[u1])
  assert (s<=1).all() and (s>=-8).all()
  z.extend(s)""")
import json,numpy as np
from decimal import Decimal as D,getcontext
getcontext().prec=50
exec('def scores():'+s)
z=scores()
assert len(z)==83397
print(len(z),min(z),max(z),np.sum(z)*5/12/393216)
L=sum((1-D(float(i))).ln() for i in z)
print((1-((L-D(1000).ln())/393216).exp())*5/12)
