from itertools import product
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
M={k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9}
V={(s,s*j,0) for s in (1,-1) for j in range(3)}
lam=F(5,3)
dot=lambda a,b:9*sum(x*y for x,y in zip(a,b))
q=lambda x:1+dot(x,x)+lam
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def neg(x):return tuple(-y for y in x)
def rt(x):return F(isqrt(int(10**16*x))+1,10**8)
r={p:1/q(p) for p in M}
S=sum(r.values())
delta=S/2-lam
print('S,delta',float(S),float(delta),float((3*S**2-6*lam*S+9*lam**2)/24))
v2=defaultdict(F)
for x,y in product(M,repeat=2):v2[sub(x,y)]+=r[x]*r[y]
v3={p:sum(r[x]*v2[sub(p,x)] for x in M) for p in M}
acc=[]
for j in range(3):
 a=(1,j,0)
 def term(x,y,z):
  d=sub(a,x)
  return 4*dot(x,d)*dot(y,z) if d in M else 0
 U=defaultdict(F)
 P=defaultdict(F)
 lin=F(0);R1=F(0);R5=F(0)
 for u,v in product(M,repeat=2):
  p=sub(sub(a,u),v)
  if p not in M:continue
  z=F(term(p,u,v)+term(u,v,p)+term(v,p,u),6)
  if p==a:lin+=3*z*r[u]
  if {p,u,v}<=V:P[p,u,v]=z
  if p in V:continue
  c=3*z/sum(q(x) for x in (p,u,v) if x not in V)
  R5+=120*c*c*r[u]*r[v]*v3[p]/36
  U[v]+=c*r[u]
  R1+=c*r[u]*r[v]
  P[p,u,v]-=delta*c
 R1+=2*delta*U[a]
 R3=F(0)
 for u,v in product(M,repeat=2):
  p=sub(sub(a,u),v)
  if p not in M:continue
  b=(P[p,u,v]+P[u,v,p]+P[v,p,u]-U[p]-U[u]-U[v])/3
  R3+=6*b*b*r[p]*r[u]*r[v]
 print(j,*map(float,(lin,R1,(lin-R1)**2*r[a],R3,R5)))

 acc.append((lin-R1,R3+R5))
from math import factorial
assert (3*S**2-6*lam*S+9*lam**2)/24<F('1.045')
assert sum(F('1.045')**i/factorial(i) for i in range(20))+2*F('1.045')**20/factorial(20)<F('2.85')
E=L2=YS=YU=SL=0
for j,(c,b) in enumerate(acc):
 v=F(['.000747','.000438','.000223'][j])
 u=v+F('.000001')
 k=[10,19,46][j]
 E+=2*(F('2.85')*b/v+c*c/5)
 L2+=2*c*c*(1/F(k)/v+F(1,5))
 YS+=2*c*[122,83,29][j]/u
 YU+=2*c*[145,99,35][j]/v
 SL+=2*c*c*(1/(F(k)+F('1.685'))/u+F(1,5))
R=F(5656000000)
rho=F(223,224)
B=4*F(7,8)**2*F(10,256)/50**4/112
print('E L2 YS YU SL',*map(float,(E,L2,YS,YU,SL)))
print('gap bounds',float(B*(rho*(rt(SL)-F(1,10**7)-rt(E))**2+YS-rt(E*R))),float(B*(rho*(rt(L2)+rt(E))**2+YU+rt(E*R))))
print('info upper',float(B*56*(rt(R)+rt(L2)+rt(E))**2))
Lmin=rt(SL)-F(1,10**7)-rt(E)
Lmax=rt(L2)+rt(E)
assert Lmin>0 and B*(rho*Lmin**2+YS-rt(E*R))>F('.1487')
assert B*(rho*Lmax**2+YU+rt(E*R))<F('.5462')
for s in (1,F(111,112)):
 print('better upper',float(B*56*((s*Lmax)**2+2*s*(YU+rt(E*R))+R)))
