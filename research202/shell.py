from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research200/cert.py').read_text().split('import numpy')[0])
from collections import Counter
terms=Counter(K.values())
V=R('1.631')
for j in range(160):
 lo=R(j)/10
 hi=lo+R('.1')
 low=sum(n*t/(1+t+hi/2) for t,n in terms.items())-s(V*sum(n*t*t/(1+t+lo/2)**3 for t,n in terms.items()))
 U=(123-lo-R('.955')*low)/(1/R(6)-R('.045'))
 assert U<121
H=R(11)
w={k:1+t+H/2 for k,t in K.items()}
for omit in [(9,),(9,18),(9,18,45)]:
 def d(j,k):
  i=tuple(-a-b for a,b in zip(j,k))
  if i not in K or K[i] in omit or K[j] in omit:return 0
  return 2*(K[i]-K[j])
 import math
 M={}
 Q=0
 for k,t in K.items():
  pairs=[(K[j],K[tuple(-a-b for a,b in zip(j,k))],d(j,k)**2//2) for j in K if d(j,k)]
  M[k]=sum(y for i,j,y in pairs)
  if M[k]:
   Q=max(Q,math.ceil(sum((i+j+2)*y for i,j,y in pairs)/M[k]))
 assert all(M[k]>0 or not t for k,t in K.items())
 z=1+int(max(float((M[k]/w[k]).b) for k in K))
 c=1+int(max(float((M[k]/w[k]**2).b) for k in K))
 assert all(M[k]/w[k]<z and M[k]/w[k]**2<c for k in K)
 assert all(sum((2*K[j]+2)*d(j,k)**2//2 for j in K)<=Q*M[k] for k in K)
 a=sum(M[k]/w[k] for k in K)
 I=((s(c*V)+s(c*V+4*a))/2)**2
 assert a>2*z
 G=I*sum(M.values())/(a-2*z)**2
 den=G+Q+s(246)*H/2+R('.04')*s(80*B*(R(Q)/2-1))+s(2*L)
 num=R('.0004')*(a-z)**2/I
 print(omit,Q,z,c,num/den)
 assert num/den>R(['.2967','.1677','.1069'][len(omit)-1])
assert R(1)/3-(2*R('.2967')+R('.1677')+R('.1069'))/(12*V)<R('.289')
