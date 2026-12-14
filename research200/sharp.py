from pathlib import Path
exec(Path(__file__).with_name('cert.py').read_text().split('import numpy')[0])
from collections import Counter
# tangent: t/I >= 2t/q - t I/q^2, if I>=q convex, use q/I squared in score argument directly
for j in range(160):
 lo=R(j)/10
 hi=lo+R('.1')
 terms=Counter(K.values())
 A0=sum(n*t/(1+t+hi/2) for t,n in terms.items())
 Z=sum(n*t*t/(1+t+lo/2)**3 for t,n in terms.items())
 low=A0-s(Z/2)
 assert low>98
 U=(123-lo-R('.955')*low)/(1/R(6)-R('.045'))
 assert U<R('106')
 assert lo*lo<R('106') or lo*lo>U
# matrix bound via trace high power on integer-scaled data
from sympy import Matrix,diag
P=[k for k in K if M[k]]
T=Matrix([[2*(K.get(tuple(-a-b for a,b in zip(j,k)),w)-w) for k in P] for j,w in K.items()])
W=67*diag(*[M[k] for k in P])-T.T*T
# fraction-free symmetric elimination
h=W.tolist()
p=1
for j in range(len(P)):
 q=h[j][j]
 assert q>0
 for i in range(j+1,len(P)):
  for k in range(i,len(P)):
   v=h[i][k]*q-h[j][k]*h[j][i]
   assert v%p==0
   h[i][k]=v//p
 p=q
# use grouped weights on real components
H=R('10.3')
w={k:1+t+H/2 for k,t in K.items()}
a=sum(M[k]/w[k] for k in K)
b=sum(M[k]**2/w[k]**3 for k in K)
z=R(9100)
assert all(M[k]/w[k]<z for k in K)
# weighted S2 <= a+sqrt(b/2)*sqrt(weighted S2/min a?) 
# E <S,W S> <= a+sqrt(.5 max(W)*E<S,W S>)
c=R(345)
assert all(M[k]/w[k]**2<c for k in K)
I=((s(c/2)+s(c/2+4*a))/2)**2
G=I*sum(M.values())/(a-2*z)**2
den=G+R('104.4')+s(134)*H/2+R('.04')*s(80*B*R('51.2'))+s(2*L)
num=R('.0004')*(a-z)**2/I
print(a,G,den,num,num/den)
assert num/den>R('.4355')
