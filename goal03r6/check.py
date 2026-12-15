"""Integer test on stored binary64 columns plus independent inverse-lift checks."""
from pair import *
from edge import decode
from factor import checked
from fractions import Fraction as Q
data=np.load(here6/'joint8.npz');Y=data['X'];y=data['y']
scale=2**120
def rounded(x):
 a=Q(float(x))*scale
 assert a.denominator==1
 return a.numerator
def gram():
 a=b=c=0
 for row in Y:
  i,j=map(rounded,row)
  a+=i*i;b+=i*j;c+=j*j
 i,j=map(rounded,y)
 for cut in (792,793):
  A=10000*a-cut**2*i*i;B=10000*b-cut**2*i*j;C=10000*c-cut**2*j*j
  print('Gram threshold',cut/100,'first and determinant signs',A>0,A*C>B*B)
  assert (A>0 and A*C>B*B)==(cut==792)
gram()
if '--gram-only' in sys.argv:sys.exit(0)
ix=load(5)[0]
x,n,_,_=edge(ix)
d=decode(x)
ids=dict(zip(x,range(len(x))))
z=np.load(here6/'static.npz')['z'][len(ix):]
f,g=drift(U),drift(V)
def fold(p):return len(set(map(tuple,np.sort(act[:,p],axis=1).tolist())))
def fact(p):return math.prod(math.factorial(k) for k in Counter(p).values())
def verify(p):
 orbit=set(map(tuple,np.sort(act[:,p],axis=1).tolist()))
 val=np.zeros(2)
 for tri in set(it.combinations(p,3)):
  k=H.get(tuple(np.sum([P[t] for t in tri],axis=0)))
  if k is None:continue
  a=list(p)
  for t in tri:a.remove(t)
  a.append(k)
  val-=z[ids[canon(np.array([a]))[0]]]*a.count(k)/(fold(tuple(a))*fact(tri))
 raw=np.zeros(2)
 for t in orbit:
  for a in set(it.combinations(t,4)):
   if a not in f:continue
   v=list(t)
   for i in a:v.remove(i)
   b=tuple(v)
   if b in g:raw+=2*f[a][1]*g[b][1]*(weights(b)-weights(a))
 return (val+raw/len(orbit))*math.sqrt(len(orbit)*fact(p)/q[list(p)].prod()),np.linalg.norm(raw)>0
count=0
for i in set([*np.linspace(0,len(Y)-1,11,dtype=int),*np.argsort(-abs(Y[:,0]))[:12]]):
 p=tuple(data['u'][i]//(128**np.arange(8))%128)
 v,hit=verify(p);count+=int(hit)
 np.testing.assert_allclose(v,Y[i],atol=2e-22,rtol=1e-9)
print('independent inverse checks, including direct overlap',count)
assert count>0
