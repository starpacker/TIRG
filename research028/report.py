from fractions import Fraction as Q
from pathlib import Path
import ast,sys
here=Path(__file__).resolve().parent
def lines(path):
 b=path.read_bytes()
 return b.decode('utf-16' if b[:2]==b'\xff\xfe' else 'utf-8-sig').splitlines()
def enclosure(i,p):
 w=Q('1e-6')
 def total(side,dir):
  return sum(Q(x) for x in p[side][dir*2:dir*2+2])*(1+(2*side-1)*w)
 def score(side):
  f=total(side,0);r=total(1-side,1)
  return (f-r)/(f+r)
 l,u=score(0),score(1)
 assert l<u and l*u>0
 # outward to 1e-8
 print(i,format((l*10**8//1)/1e8,'.8f'),format(-(-u*10**8//1)/1e8,'.8f'),float(u-l))
 return l,u
records={int(s.split()[1]):ast.literal_eval(s.split(' ',2)[2]) for s in lines(here/'weights.txt') if s.startswith('weights ')}
if '--partial' not in sys.argv:assert set(records)==set(range(8))
ref={int(s.split()[1]):Q(s.split()[-1]) for s in lines(here.parent/'research024/transfer.txt') if s.startswith('film ')}
for i,p in records.items():
 l,u=enclosure(i,p)
 assert l<=ref[i]<=u
