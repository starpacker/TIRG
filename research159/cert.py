from mpmath import iv
from itertools import product
R=iv.mpf
iv.dps=32
t=lambda k:sum(x*x for x in k)
K={k for k in product(range(-9,10,3),repeat=3) if t(k)<=81}
for p in K:
 if t(p):
  s=sum((t(q)-t(r))**2 for q in K if (r:=tuple(x+y for x,y in zip(p,q))) in K)
  assert 16*s<=68832*t(p)
ev=R('.026087')/R('.016')
A=470
phi=R('.0004')*A/(1-R('.0336')*iv.sqrt(A))
# high U contribution using 157
beta=R('.453')
L=10000
u0=1476/beta
ut=1476*iv.sqrt(u0*L)/(beta*L-1476)*iv.exp(R('.012')*(u0-L))
# max(1,U/10000) powers with A <=8100*sqrt(U/10000) above
def tail(p):
 return 50000**p*(A*iv.exp(R('95.324')-R('.3')*A)+8100*ut/L)
V4=(R('.75')*R('6.8832')*(A*ev+tail(2))+(R('.008')+1/R(A))*tail(4))/(1-phi)
print(phi,ut,tail(4),V4)
def hp(p,x,V):
 a=R(x)
 z=R('.0004')*a/(1-R('.0336')*iv.sqrt(a))
 def b(k):
  return 50000**k*(a*iv.exp(R('95.324')-R('.3')*a)+8100*ut/L)
 return ((R('.5')+R(p-2)/8)*R('6.8832')*(a*V+b(p-2))+R('.008')*b(p))/(1-z)
for j in [420,430,440,450]:
 v=hp(4,j,ev)
 print(j,v)
for j in [485,490,495,500,505,510]:
 print(j,hp(6,j,hp(4,440,ev)))
v4=hp(4,450,ev)
v6=hp(6,490,v4)
print(v4,v6)
assert v4<10500 and v6<170000000
