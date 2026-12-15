"""Replay only the archived 8 paths. No KL estimate from these numbers."""
from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research316/prefix.py').read_text().split('def calc(data')[0])
import math
def series(s,t):
 out=[1.,s]
 for j in range(2,55):out.append((s*out[-1]-2*t*out[-2])/j)
 return np.array(out)
worst=np.zeros(4)
for path in paths:
 _,f,r,_=collect(path)
 for i,arr in enumerate([f[:64],r[::-1][:64]]):
  for j in range(4):
   S,L=np.array(path[4])[2*i:2*i+2,j]
   c=series(g*S,g*g*L/2)
   prod=np.array([1.])
   for plus,minus in np.log(arr[:,j]):
    prod=np.convolve(prod,series((plus-minus)/2,-(plus+minus)/2))[:55]
   raw=math.exp(g*S-g*g*L/2)
   even=math.exp(-g*g*L/2)*math.cosh(g*S)
   worst=np.maximum(worst,[max(abs(prod-c)),abs(sum(c)-raw),abs(sum(c[::2])-even),abs(sum(prod[::2])-even)])
   assert prod[0]==1 and np.all(c[::2]==series(-g*S,g*g*L/2)[::2])
print('archive only: convolution vs whole, full vs exp, even vs cosh, convolution vs cosh',worst)
assert max(worst)<1e-10
