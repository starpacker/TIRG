from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,permutations
import contextlib,io,json,sys
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/joint.py'
ratio=sys.argv[-1];sys.argv=[str(src),'--joint',ratio]
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('# Directed decimal guards')[0],e)
W=e['W']; neg=e['neg']; iv=e['iv']; cv=e['crossvec'];dg=e['delta_gamma']
rots=e['rots'];M=e['M'];P=e['P']
def scalar(roots):
 z=defaultdict(F)
 for ix,sg in rots:
  rr=tuple(sorted(tuple(sg[j]*k[ix[j]]for j in range(3))for k in roots))
  z[rr]+=F(1,len(rots))
 return z
def grad(p):
 g=defaultdict(lambda:defaultdict(F))
 for r,v in p.items():
  for k in set(r):
   l=list(r);l.remove(k);g[neg(k)][tuple(l)]+=r.count(k)*v
 return g
tr=[grad(scalar(t))for t in [((1,0,0),(1,2,0),(-2,-2,0)),((1,1,0),(1,1,0),(-2,-2,0)),((0,0,0),)]]
W1=dg(M);W2=dg(P)
G=[[iv(cv(x,y))[:2]for y in tr]for x in tr]
B=[[iv(cv(x,y))[:2]for y in tr]for x in [W1,W2]]
print(json.dumps({'G':[[list(map(float,z))for z in r]for r in G],'B':[[list(map(float,z))for z in r]for r in B]},indent=2))
