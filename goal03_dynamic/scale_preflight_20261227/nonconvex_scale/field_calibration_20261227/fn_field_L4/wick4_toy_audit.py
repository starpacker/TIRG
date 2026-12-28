"""Independent exact meet-in-middle edge enumeration vs modular contraction."""
from pathlib import Path
from itertools import product,permutations
from collections import defaultdict
import subprocess,json
from wick4_exact import G,ES,primes,N
P=Path(__file__).parent
def iso(r,a,z):
 D={(0,0,0):z}
 for i in range(3):
  for s in (-1,1):k=[0]*3;k[i]=s*r;D[tuple(k)]=a
 return D
def test(weights):
 assert all(weights[tuple(k[i]*s for i,s in zip(p,e))]==v for k,v in weights.items()for p in permutations(range(3))for e in product((-1,1),repeat=3))
 p,w=primes(100)[0][0]
 inp=[f'{len(G)} 1']+[' '.join(map(str,g))for g,_ in G];Z=[0]*N
 for k,v in weights.items():Z[((k[0]%13)*13+k[1]%13)*13+k[2]%13]=v
 inp.extend([f'{p} {w}',' '.join(map(str,Z))])
 out=subprocess.run([str(P/'wick4_modular')],input='\n'.join(inp)+'\n',capture_output=True,text=True,check=True)
 vals=list(map(int,out.stdout.split()));assert vals[0]==p
 result=[]
 def half(edges):
  D=defaultdict(int)
  for ks in product(weights,repeat=len(edges)):
   div=[0]*12;prod0=1
   for a,(i,j)in zip(ks,edges):
    for d,v in enumerate(a):div[3*i+d]+=v;div[3*j+d]-=v
    prod0*=weights[a]
   D[tuple(v%13 for v in div)]+=prod0
  return D
 for (g,_),z in zip(G,vals[1:]):
  edges=[pair for n,pair in zip(g,ES)for j in range(n)];m=len(edges)//2
  A=half(edges[:m]);B=half(edges[m:]);val=sum(v*B.get(tuple(-x%13 for x in k),0)for k,v in A.items())
  assert val%p==z,(g,val,z)
  result.append(dict(graph=g,integer_sum=val))
 return result
out=dict(scope='exact independent toy Fourier edge enumeration, all graph types including complete K4 matching; each input signed-permutation invariant',fixtures=[test({(0,0,0):2}),test(iso(1,3,2)),test(iso(2,1,4))],total=3*len(G),passed=True)
print('PASS',out['total']);(P/'WICK4_TOY_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
