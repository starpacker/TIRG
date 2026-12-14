from fractions import Fraction as R
from itertools import product
from math import isqrt
K=[p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9]
E=[p for p in K if not p[0]%2]
O=[p for p in K if p[0]%2]
A=[(s,s*j,0) for j in range(3) for s in (1,-1)]
q=lambda p:1+9*sum(x*x for x in p)
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
dot=lambda a,b:9*sum(x*y for x,y in zip(a,b))
def root(x):
 return R(isqrt(int(x*10**16))+1,10**8)
z={}
f={}
for a in A:
 z[a]=0
 for e in E:
  p=sub(a,e)
  f[a,e]=R(4*dot(p,e)**2,q(p)*q(e)) if p in O else R(0)
  z[a]+=f[a,e]
sig={(a,b):2*sum(f[a,e]*f[b,e] for e in E) for a,b in product(A,repeat=2)}
v={a:R(['.000747','.000438','.000223'][abs(a[1])]) for a in A}
upper={a:v[a]+R('.000001') for a in A}
w={a:1/v[a] for a in A}
d={a:root(w[a]*q(a)) for a in A}
def gram(d):
 return sum((z[a]*d[a])**2 for a in A)+sum(d[a]*d[b]*r for (a,b),r in sig.items())
one={a:R(1) for a in A}
T=root(gram(one)*gram(w))
rat=max(q(a)*v[a] for a in A)/min(q(a)*v[a] for a in A)
assert (rat+1)**2<=4*rat*R('1.013')**2
L=R('1.013')*gram(d)
hit={p:sum(R(1,q(e)*q(b)) for a in A for e in E if (b:=sub(sub(e,a),p)) in E)/q(p) for p in O}
N=T*(sum(hit.values())+4*max(hit.values()))
o=sum(R(1,q(p)) for p in O)
e0=sum(R(1,q(p)) for p in E)
H=T/2*(e0+6*(o+R(4,10)))
def slope(u,v):
 r=max(sum(u[a]*f[a,e]*q(p) for a in A if (p:=sub(a,e)) in A) for e in E)
 return root(r*sum(v[a]*z[a] for a in A))
G=(slope(w,one)+slope(one,w)+root(N))**2
print('L,H,N,G,total',*map(float,(L,H,N,G,L+H+G)))
assert L+H+G<5660000000
rho=R(223,224)
def lower(a):
 j=abs(a[1])
 return [122,83,29][j]+2*rho*[38,42,32][j]
m=sum(lower(a)**2/(upper[a]*(R(1,q(a))+upper[a]/5)) for a in A)
gap=2*R(7,8)**2*R(10,256)/50**4*(m-L-H-G)/(112*2*rho)
print('threshold, gap',float(m),float(gap))

assert gap>R('.0562')
rho=R(111,112)
assert sum(lower(a)**2/(upper[a]*(R(1,q(a))+upper[a]/5)) for a in A)>L+H+G
