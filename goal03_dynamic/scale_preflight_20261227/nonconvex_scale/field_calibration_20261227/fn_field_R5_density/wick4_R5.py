"""Exact quartic centered density fourth moment by finite integer Wick network.
No sampling; modular separable DFT and CRT reconstruct positive Fourier count."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,lcm,prod
import sys,itertools,json,subprocess,collections,time
import sympy as sy
sys.path.insert(0,str(Path(__file__).parent.parent))
from r5_moments import W,K
P=Path(__file__).parent;ES=list(itertools.combinations(range(4),2));N=21**3
def canon(g):
 a={(i,j):g[k]for k,(i,j)in enumerate(ES)}
 return min(tuple(a[tuple(sorted((p[i],p[j])))]for i,j in ES)for p in itertools.permutations(range(4)))
def graphs():
 G=collections.defaultdict(int);counts=collections.Counter()
 for g in itertools.product(range(5),repeat=6):
  d=[sum(g[k]for k,q in enumerate(ES)if i in q)for i in range(4)]
  if any(x not in (2,4)for x in d):continue
  c=prod(factorial(x)for x in d)//prod(factorial(x)for x in g)
  assert c*prod(factorial(x)for x in g)==prod(factorial(x)for x in d)
  k=canon(g);G[k]+=c;counts[d.count(2)]+=1
 return sorted(G.items()),dict(counts)
G,counts=graphs()
assert sum(1 for g,c in G if all(g))==1
print('network groups',len(G),'labelled',counts,flush=True)
def primes(bound):
 q=(1<<61)-1;q-=((q-1)%21);prod0=1;out=[]
 while prod0<=bound:
  while not sy.isprime(q):q-=21
  for a in range(2,1000):
   w=pow(a,(q-1)//21,q)
   if pow(w,3,q)!=1 and pow(w,7,q)!=1:break
  assert pow(w,21,q)==1 and w!=1
  out.append((q,w));prod0*=q;q-=21
 # one additional prime verifies reconstructed residues independently
 while not sy.isprime(q):q-=21
 for a in range(2,1000):
  w=pow(a,(q-1)//21,q)
  if pow(w,3,q)!=1 and pow(w,7,q)!=1:break
 return out,prod0,(q,w)
def calc(c):
 s=[1/(F(int(k))+c)for k in K]
 S={tuple(int(x)for x in k):v for k,v in zip(W,s)}
 assert all(S[tuple(k[i]*z for i,z in zip(p,e))]==v for k,v in S.items()for p in itertools.permutations(range(3))for e in itertools.product((-1,1),repeat=3))
 D=lcm(*(x.denominator for x in s));n=[int(x*D)for x in s];bound=sum(n)**8
 ps,M,check=primes(bound);assert M>bound
 idx=lambda k:((int(k[0])%21)*21+int(k[1])%21)*21+int(k[2])%21
 inp=[f'{len(G)} {len(ps)+1}']+[' '.join(map(str,g))for g,_ in G]
 for p,w in ps+[check]:
  assert all(sum(pow(w,k*j,p)for j in range(21))%p==0 for k in range(1,21))
  assert N*pow(N,p-2,p)%p==1
  Z=[0]*N
  for k,v in zip(W,n):Z[idx(k)]=v%p
  inp.append(f'{p} {w}');inp.append(' '.join(map(str,Z)))
 t=time.perf_counter();out=subprocess.run([str(P/'wick4_R5')],input='\n'.join(inp)+'\n',text=True,check=True,capture_output=True)
 V=[list(map(int,l.split()))for l in out.stdout.splitlines()];assert [l[0]for l in V]==[p for p,w in ps+[check]]
 values=[0]*len(G);MM=1
 for row in V[:-1]:
  p=row[0];mi=pow(MM,-1,p)
  for j,a in enumerate(row[1:]):values[j]+=MM*((a-values[j])*mi%p)
  MM*=p
 assert MM==M
 groups=collections.defaultdict(F);details=[]
 for (g,coef),v,cv in zip(G,values,V[-1][1:]):
  e=sum(g);assert 0<=v<=sum(n)**e and v%check[0]==cv
  d=[sum(g[k]for k,q in enumerate(ES)if i in q)for i in range(4)];j=d.count(2)
  val=F(v,D**e);groups[j]+=coef*val
  details.append(dict(graph=g,weight=coef,degrees=d,integral=[val.numerator,val.denominator]))
 # Independently check disconnected 2+2 graphs and all-degree2 formula.
 v2=2*sum(x*x for x in s);v4=12*(sum(x*x for x in s))**2+48*sum(x**4 for x in s)
 assert groups[4]==v4,(groups[4],v4)
 return dict(c=[c.numerator,c.denominator],groups={j:[v.numerator,v.denominator]for j,v in groups.items()},network_details=details,denominator_bits=D.bit_length(),integer_bound_bits=bound.bit_length(),CRT_primes=[p for p,w in ps],independent_prime=check[0],actual_seconds=time.perf_counter()-t,all_degree2_exact_check=True)
def moment(c,b,u,row):
 return sum((F(*v)*b**int(j)*(-u/24)**(4-int(j))for j,v in row['groups'].items()),F(0))
if __name__=='__main__':
 rows=[]
 for arg in sys.argv[1:] or ['2.9','3.0']:
  c=F(arg);r=calc(c);rows.append(r);print(c,'bits',r['integer_bound_bits'],'primes',len(r['CRT_primes']),'seconds',r['actual_seconds'],flush=True)
 (P/'WICK4_R5_EXACT.json').write_text(json.dumps(dict(scope='exact mathematical Gaussian fourth central moments; integer Fourier network CRT with independent prime, no data',labelled_counts=counts,graphs=len(G),rows=rows),indent=2)+'\n')
