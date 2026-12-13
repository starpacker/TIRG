from pathlib import Path
import numpy as np
from fractions import Fraction as F
def folded(x,h,R):
 if abs(x)>R:return np.zeros(1)
 n=round(2*R/h)
 assert abs(n*h-2*R)<1e-14
 z=x+R
 r=z%h
 assert 0<r<h and r!=h/2
 return (np.arange(n)[:,None]*h+np.array([r,h-r])-z).ravel()
def stress():
 # Compact slice [0,1], arbitrary shift. Include derivative jump of a rejection-like kink.
 for n in [2,4,8,16,32,64]:
  f=lambda x:1+x+abs(x-F(3,7))
  exact=F(3,2)+(F(3,7)**2+F(4,7)**2)/2
  h=F(1,n)
  r=h/8
  def avg(t):return sum(f(j*h+t) for j in range(n))/n
  plain=avg(r)-exact
  pair=(avg(r)+avg(h-r))/2-exact
  assert abs(pair)<=2*h*h/16
  print('kink',n,float(plain),float(pair))
if __name__=='__main__':
 stress()
 source=Path(__file__).resolve().parents[1]/'research024/transfer.py'
 code=source.read_text()
 key='return h*np.arange(np.ceil((-R-x)/h),np.floor((R-x)/h)+1)'
 assert code.count(key)==1
 ns={'__name__':'transfer','__file__':str(source),'folded':folded}
 exec(compile(code.replace(key,'return folded(x,h,R)'),str(source),'exec'),ns)
 for j,path in enumerate(ns['ctx']['paths']):
  data=ns['collect'](path)
  for i in range(4):
   print('pair',4*j+i,*[ns['solve'](data,i,h,3,'full') for h in [.1,.05]],flush=True)
