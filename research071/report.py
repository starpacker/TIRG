from pathlib import Path
from fractions import Fraction as F
import numpy as np,ast
here=Path(__file__).resolve().parent
def lines(f):
 b=f.read_bytes()
 return b.decode('utf-16' if b[:2]==b'\xff\xfe' else 'utf-8-sig').splitlines()
central={int(l.split()[1]):ast.literal_eval(l.split(' ',2)[2]) for l in lines(here.parent/'research028/weights.txt') if l.startswith('weights ')}
data={int(l.split()[0]):ast.literal_eval(l.split(' ',1)[1])[1] for l in lines(here/'raw.txt')}
for i in range(8):
 z=np.load(here.parent/'research027'/('movie%d.npz'%i))
 a=np.arange(7)
 assert max((abs(z['A'])*7.1**(a[:,None]+a)).sum((1,2)))<2000
 assert z['V'].max()<1
for i,t in data.items():
 lo,hi=central[i]
 l=[F(x)*F('.999999') for x in lo]
 extra=[8*F(x)+F('2e-9') for x in t]
 u=[F(x)*F('1.000001')+e for x,e in zip(hi,extra)]
 def score(f,r):
  p=sum(f[:2]);q=sum(r[2:])
  return (p-q)/(p+q)
 left,right=score(l,u),score(u,l)
 print(i,format((left*10**8//1)/1e8,'.8f'),format(-(-right*10**8//1)/1e8,'.8f'),float(max(e/x for e,x in zip(extra,l))),left*right>0)
assert set(data)==set(range(8))
