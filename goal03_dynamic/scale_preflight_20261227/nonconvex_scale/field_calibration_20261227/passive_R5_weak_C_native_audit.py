"""Independent exact small tensor enumeration vs native grouped overlap engine."""
from passive_R5_weak_C_sym_tensor import *
import subprocess
from itertools import product,combinations_with_replacement
def run():
 W=[(-1,0,0),(0,0,0),(1,0,0)];s=[Fr(2,5),Fr(3,5),Fr(2,5)];tests=[]
 for G in (2,3):
  for k in (1,2,3):
   D={t:Fr(1+((sum(t)*7)%5),2+len(set(t))) * (-1)**sum(t)for t in combinations_with_replacement(range(3),k)}
   out=defaultdict(Fr)
   for T in product(range(3),repeat=k):
    for L in product(range(3),repeat=G):
     if sum(W[i][0]for i in T+L):continue
     out[tuple(sorted(T+L))]+=D[tuple(sorted(T))]
   exact=sum(v*v*prod(s[i]for i in t)*prod(factorial(q)for q in Counter(t).values())for t,v in out.items())
   data=[f'3 1 {k} {G} {len(D)}']+[' '.join(map(str,w))+' '+str(float(v))for w,v in zip(W,s)]+[' '.join(map(str,t))+' '+str(float(v))for t,v in D.items()]
   q=subprocess.run([str(HERE/'passive_R5_weak_C_sym_overlap')],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True)
   a=q.stdout.splitlines()[-1].split();bound=Fr(a[-1]);assert bound>=exact and bound-exact<Fr(1,1000)*max(exact,1),(G,k,bound,exact)
   tests.append(dict(G=G,k=k,exact=str(exact),upper=str(bound),relative_slack=float((bound-exact)/max(exact,Fr(1,10**30)))))
 # Coordinate encoding safety for all legitimate R5 mode lookup ranges.
 # Negative digits below offset−32 borrow to digit>=120, cannot alias
 # any query target with all offset digits inside [17,47] for charge blocks
 # or [27,37] for physical modes. Enumerate each coordinate range.
 def enc(q):return ((q[0]+32)*128+q[1]+32)*128+q[2]+32
 valid={enc(q):q for q in product(range(-5,6),repeat=3)}
 for q in product(range(-40,41),repeat=3):
  if enc(q) in valid:assert q==valid[enc(q)]
 out=dict(scope='independent exact native overlap toy and encoding safety; no physical data',tests=tests,encoding_checks=81**3)
 (HERE/'R5_WEAK_C_NATIVE_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
