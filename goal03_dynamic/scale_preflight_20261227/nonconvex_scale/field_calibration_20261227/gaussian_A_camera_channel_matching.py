"""Exact grouping of physical Gaussian A static closure by stationary χ triad.
Uses prior audited symbolic contractions, no new observations."""
from pathlib import Path
from collections import defaultdict
import json
import sympy as sy
m,g=sy.symbols('m g',positive=True)
D=json.load(open('PHYSICAL_A_GAUSSIAN_SYMBOLIC_CLOSURE.json'))
G=defaultdict(lambda:0)
for e in D['terms']:
 k=tuple(sorted(tuple(x)for x in e['remaining']))
 G[k]+=sy.sympify(e['term'],locals={'m':m,'g':g})
a=(1,0,0);b=(1,1,0);c=(1,2,0)
visible={a,b,c,tuple(-x for x in a),tuple(-x for x in b),tuple(-x for x in c)}
rows=[];target=sy.sympify(D['symbolic'],locals={'m':m,'g':g})
assert sy.simplify(sum(G.values())-target)==0
for t,v in G.items():
 v=sy.factor(v);n,d=sy.fraction(v/g**2);n=sy.Poly(n,m);d=sy.Poly(d,m)
 assert all(x>=0 for x in d.all_coeffs())
 sign=1 if all(x>=0 for x in n.all_coeffs()) else -1 if all(x<=0 for x in n.all_coeffs()) else 0
 assert sign!=0
 assert all(sum(p[j]for p in t)==0 for j in range(3))
 assert all(p[2]==0 for p in t) and sum(p in visible for p in t)>=2
 rows.append(dict(triad=t,visible_legs=sum(p in visible for p in t),symbolic=str(v),sign_all_m_positive=sign,numeric=float(v.subs({m:6547816333015511/2251799813685248,g:.02*(5/3)**-.5}))))
out=dict(scope='exact physical Gaussian static A closure channel resolution, not full movie or actual interacting matching',total=str(target),rows=rows,total_numeric=sum(x['numeric']for x in rows))
Path('GAUSSIAN_A_CAMERA_CHANNEL_MATCHING.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
