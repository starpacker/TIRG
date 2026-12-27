"""Independent scalar and one stored observation checks for packed C++ covariance."""
from canonical_backward_bounded_cache import *
import subprocess
k=61;vv=1/(K+1.5);cl=1.974-vv.sum()/2
Q=defaultdict(float);Q[(k,)]=cl
for w,m in triples(tuple(M.keys[k])):Q[w]-=m/6
P=defaultdict(float)
for w,c in Q.items():
 P[tuple(sorted(w+(k,)))]+=c
 for j,i in enumerate(w):
  if i==k:P[w[:j]+w[j+1:]]+=c*vv[k]
def nsq(P):return sum(c*c*prod(vv[i]for i in w)*prod(factorial(x)for x in Counter(w).values())for w,c in P.items())
aa=np.exp(-1.5*.013);rows=[]
for name,words,expected in [('no_past','1 0.013\n0 1\n1 1 61\n',nsq(Q)),('one_past','1 0.013\n1 1 0 61\n1 1 61\n',aa*aa*nsq(P)+vv[k]*(1-aa*aa)*nsq(Q))]:
 f=here/f'canonical_compact_unit_{name}.dat';f.write_text(words)
 p=subprocess.run([str(here/'canonical_backward_compact'),str(f)],capture_output=True,check=True,text=True)
 got=json.loads(p.stdout)['square'];err=abs(expected-got)
 assert err<1e-12
 rows.append(dict(name=name,analytic=float(expected),compact=got,absolute_error=float(err)))
out=dict(scope='two independent small exact-in-algebra unit tests, numerical comparison',rows=rows)
(here/'canonical_backward_compact_unit_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
