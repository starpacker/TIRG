from pathlib import Path
from mpmath import iv
import math
R=iv.mpf
iv.dps=32
root=Path(__file__).resolve().parents[1]
table={int(x.split()[0]):R(x.split(',')[1].split(']')[0]) for x in (root/'research273/price.txt').read_text(encoding='utf-16').splitlines() if '[' in x}
def norm(r):
 c=iv.log(4096/r)/6
 return min(iv.sqrt(R(1)/6),iv.sqrt(2*r*(c*c+2*c/6+R(2)/36)))/46
def tail(n,a,b):
 v=R(0)
 for j in range(n+2,102,2):
  v+=((2*b)**j-(2*a)**j)/math.factorial(j)
 v+=2*(2*b)**102/math.factorial(102)
 return iv.sqrt(v)
for n in range(8,42,2):
 lo=R(0)
 r=R(1)
 total=R(0)
 for k in list(table)+[41]:
  hi=R(k)/10
  total+=norm(r)*tail(n,lo,hi)
  lo=hi
  r=table.get(k)
 print(n,total.b)
