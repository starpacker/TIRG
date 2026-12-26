"""Independent high-precision finite matrix check of the direct projection / nonuniform bound."""
import mpmath as mp,random
mp.mp.dps=65
r=random.Random(404021)
def sq(x):return sum(y*y for y in x)
tests=0
for n in range(20):
 p=[[mp.mpf(r.randrange(1,400))/100 for h in range(7)]for c in range(5)]
 P=[[mp.mpf(r.randrange(1,400))/100 for h in range(7)]for c in range(5)]
 for v in (p,P):
  z=sum(map(sum,v))
  for i in range(5):
   for j in range(7):v[i][j]/=z
 q=p[::-1];Q=P[::-1]
 c0=mp.mpf('1.2')
 for t in [mp.mpf('-0.99'),mp.mpf('-0.3'),mp.mpf('0'),mp.mpf('0.7'),mp.mpf('0.99')]:
  def terms(p,q):
   a=[[(x-y)/2 for x,y in zip(X,Y)]for X,Y in zip(p,q)]
   w=[[(x+y+t*(x-y))/2 for x,y in zip(X,Y)]for X,Y in zip(p,q)]
   W=list(map(sum,w));F=[sum(A)/mp.sqrt(z)for A,z in zip(a,W)]
   f=[[x/mp.sqrt(y)for x,y in zip(A,Z)]for A,Z in zip(a,w)]
   e=[[mp.sqrt(y/z)for y in Z]for Z,z in zip(w,W)]
   return a,w,W,F,f,e
  a,w,W,F,f,e=terms(p,q);b,v,V,G,g,k=terms(P,Q)
  h=[sq([x-y for x,y in zip(E,K)])for E,K in zip(e,k)]
  l=mp.sqrt(sq([y-c0*x for x,y in zip(F,G)]))
  first=mp.sqrt(sum(sq([y-c0*x for x,y in zip(X,Y)])for X,Y in zip(f,g)))
  second=mp.sqrt(sum(sq(X)*z for X,z in zip(f,h)))
  assert l<=first+c0*second+mp.mpf('1e-60')
  H=sum(sq([mp.sqrt(x)-mp.sqrt(y)for x,y in zip(X,Y)])for X,Y in zip(w,v))
  assert sum(x*y for x,y in zip(W,h))<=4*H+mp.mpf('1e-60')
  beta=mp.mpf('0.5')
  tail=sum(x*x for X,A,Z in zip(f,a,w)for x,y,z in zip(X,A,Z)if (y/z)**2>beta)
  assert second**2<=4*beta*H+2*tail+mp.mpf('1e-60')
  tests+=1
print('PASS',tests,'independent nonuniform finite-projection identities (65-digit arithmetic)')
