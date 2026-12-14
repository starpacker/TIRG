from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research134'))
from layout import *
here=Path(__file__).resolve().parent
from fractions import Fraction as Q
def h2(a,b):
 c=sub(a,neg(b))
 A=dot(a,a);B=dot(b,b);C=dot(c,c)
 return Q(2*(A*B-dot(a,b)**2),A+B+C) if 0<C<=9 else Q(0)
def symbols():
 O={tuple(sorted(map(abs,sub(x,neg(y))))) for x in K0 for y in K0}
 for d in sorted(O):
  p=[x for x in sorted(K0) if sub(d,x) in K0 and x<=sub(d,x) and (dot(x,x) or dot(d,d))]
  h=[h2(x,sub(d,x)) for x in p]
  for a in h:
   for b in h:yield a*b
K0={x for x in product(range(-3,4),repeat=3) if dot(x,x)<=9}
if __name__=='__main__':
 src=(here.parent/'research134/search.py').read_text().split("if __name__")[0].replace('from layout import *','').replace('here/','here.parent/"research134"/').replace('base=(C','f=np.array(list(symbols()),float)\n base=(C')
 exec(src)
 for c in map(int,sys.argv[1:]):
  print('target',c)
  z=solve(c,301)
  np.savez(here/('c%d.npz'%c),Z=z)
