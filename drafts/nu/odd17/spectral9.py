from fractions import Fraction as F
from math import comb,isqrt,lcm
m=F('.001883');v=F('.0000002574')
def up(u):
 d=10**18
 return F(isqrt(int(u*d*d))+1,d)
def bern(poly,cap):
 # exact polynomial supremum certificate by subdividing Bernstein form
 n=len(poly)-1
 b=[sum(poly[j]*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
 def solve(b,depth):
  if max(b)<=cap:return (depth,1,max(b))
  assert depth<24
  l=[b[0]];r=[b[-1]]
  for t in range(n):
   b=[(x+y)/2 for x,y in zip(b,b[1:])]
   l.append(b[0]);r.append(b[-1])
  a,u,c=solve(l,depth+1);b,v,d=solve(r[::-1],depth+1)
  return max(a,b),u+v,max(c,d)
 return solve(b,0)
def rho(j):
 if j<2:return F(1)
 if j<4:return F(27,32)
 if j<12:return F(822,1000)
 return F(816,1000)
def verifyfirst():
 for j in (2,4,12):
  p=[F(0)]*(2*j+1)
  for i in range(j):
   for k in range(j):
    p[i+k]+=F(1,j);p[i+k+2]-=F(1,j)
  q=rho(j)+(F(1,10**8) if j==2 else F(0))
  a,b,x=bern(p,q)
  print('rho',j,a,b,float(x))
  if j==2:assert x<=rho(j) # exact dyadic critical point
def bounds(n=48,middle=16):
 Y=0;vars=[];basic=[]
 for j in range(n+middle):
  t=min(j,n)
  X=2*j*m;B=2*m*(t*rho(t)+j-t)
  # monotonic on [0,X]
  assert Y>=3*X*X and 2*m*m>v
  vars.append(2*(m*B+up(v*(Y-B*B))+m*m+v))
  basic.append(2*(m*X+up(v*(Y-X*X))+m*m+v))
  Y+=6*basic[-1]
 return vars,basic
def certify(var,limit,n=48,t=16):
 z=var[:n]+[sum(var[n:])]
 x=F(19,20)
 weights=[(1-x**t)*(1-x*x)*x**(2*i)/2 for i in reversed(range(n))]+[(1+x**t)/2]
 c=[F(isqrt(int(a/b*10**16)),10**8) for a,b in zip(z,weights)]
 poly=[F() for _ in range(2*n+t+1)]
 for j in range(n):
  k=2*(n-j-1)
  for i,s in [(k,1),(k+2,-1),(k+t,-1),(k+t+2,1)]:poly[i]+=s*c[j]/2
 poly[0]+=c[-1]/2;poly[t]+=c[-1]/2
 A=sum(a/b for a,b in zip(z,c))
 a,b,y=bern(poly,limit/(2*A))
 print('dual sum, degree, depth, leaves, sup, cap',float(A),len(poly)-1,a,b,float(y),float(y*2*A))
 assert 2*A*y<=limit
 return c
if __name__=='__main__':
 verifyfirst()
 var,basic=bounds()
 print('raw and reduced',float(sum(basic)),float(sum(var)))
 certify(basic,F('.0761'))
 c=certify(var,F('.0687'))
 with open('dual.txt','w') as f:print(*[int(x*10**8) for x in c],file=f)
