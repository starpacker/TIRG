from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research027'))
from bernstein import *
def cert(t,n=0):
 if t.max()<-F(1,10000):return t.max()
 if n>16:raise ValueError
 return max(cert(u.T,n+1) for u in split(t))
X=matrix(F(3))
for i in range(128):
 z=dict(np.load(root/'research072'/('movie%d.npz'%i)))
 for j in np.where(~z['take'])[0]:
  t=shift(z['A'][j])
  for width in ['.45','.4','.375','.35']:
   try:
    hi=cert(X@t@matrix(F(width)).T)
    break
   except ValueError:pass
  else:raise ValueError((i,j))
  q=shift(z['L'][j]);q[0,0]=0;q[0,2]+=250
  g=abs(q)+abs(shift(z['S'][j]))
  c=sum(b*3**k for (k,l),b in np.ndenumerate(g) if l==0)
  d=sum(b*3**k*6**(l-1) for (k,l),b in np.ndenumerate(g) if l)
  w=F(width)
  assert d<10 and c<2
  print(i,j,width,float(hi),float(c+d*w-250*w*w))
