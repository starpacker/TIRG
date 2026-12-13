from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research027'))
from bernstein import *
for i in [104,110]:
 a=np.load(root/'research072'/('movie%d.npz'%i))['A'][76]
 def value(x,y):
  return sum(F(v)*x**m*y**n for (m,n),v in np.ndenumerate(a))
 x=F('2.25')
 assert value(x,x)<0<value(x,x+F('.45'))
 print(i,float(value(x,x)),float(value(x,x+F('.45'))))
 z=np.load(root/'research072'/('movie%d.npz'%i))
 q=shift(z['L'][76]);q[0,0]=0;q[0,2]+=250
 g=abs(q)+abs(shift(z['S'][76]))
 c=sum(b*3**k for (k,l),b in np.ndenumerate(g) if l==0)
 d=sum(b*3**k*6**(l-1) for (k,l),b in np.ndenumerate(g) if l)
 t=matrix(F(3))@shift(a)@matrix(F('.04')).T
 print(float(c),float(d),float(t.max()),float(c+d*F('.35')-250*F('.35')**2))
 assert t.max()< -F('.005') and c<F(1) and d<8 and max(z['V'][76])<F('.02')
 assert c<F('.317') and d<F('6.54') and t.max()< -F('.007')
 assert c+d*F('.35')-250*F('.35')**2 < -28
