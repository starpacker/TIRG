from pathlib import Path
import numpy as np
from mpmath import iv
iv.dps=32
R=iv.mpf
here=Path(__file__).resolve().parent
def bounds(i):
 co=np.loadtxt(here/f'co{i}.txt')
 p=np.arange(-6,7,2)
 lower=[]
 for row in co:
  def number(v):
   a,b=float(v).as_integer_ratio()
   return R(a)/b
  x=R(['-.006','.006'])
  slope=sum(number(v)*int(j)*iv.exp(int(j)*x) for v,j in zip(row,p))
  assert slope>3
  lower.append(float(slope.a))
 u=np.loadtxt(here/f'axis{i}.txt')[0]
 t=.006*round(u/.006)-u
 m=(co@np.exp(p*(t-.003)))*(co@np.exp(p*(t+.003)))
 print(i,len(co),min(lower),sum(m<0))
for i in range(8):bounds(i)
