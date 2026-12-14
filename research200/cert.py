from mpmath import iv
from itertools import product
iv.dps=32
R=iv.mpf
s=iv.sqrt
K={p:9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
S=sum(map(s,K.values()))
assert sum(K.values())==6372
H=R(32)
for _ in range(30):
 I=6495+R('61.5')*H
 H=s(8*(123-R('.9514')*S**2/I))
print(H)
assert H<R('15.321')
H=R('15.321')
I=6495+R('61.5')*H
M={}
for k,t in K.items():
 d=[(u,K[j]) for i,u in K.items() if (j:=tuple(-a-b for a,b in zip(i,k))) in K]
 m=sum(2*(u-w)**2 for u,w in d)
 assert 10*sum(2*(u-w)**2*(u+w+2) for u,w in d)<=1044*m
 M[k]=m
a=sum(map(s,M.values()))
z=s(max(M.values()))
G=I*sum(M.values())/(a-2*z)**2
B=R(123)/R('.9514')
# 159 p=2 sharpen ||D||^2 = ||C||^2/2 + v Db v
D=R('3.4416')*B+R('.008')*(470*R('1.631')+1)
# Frobenius symmetric D
L=R('1.7208')*B+R('.008')*(470*R('1.631')+1)
# PSD trace2 op <=1, field point density <=123
den=G+R('104.4')+s(246)*H/2+R('.04')*s(80*B*R('51.2'))+s(2*L)
num=R('.0004')*(a-z)**2/I
print(a,G,L,den,num,num/den)
import numpy as np
T=np.array([[2*(K.get(tuple(-a-b for a,b in zip(j,k)),w)-w)/np.sqrt(max(1,M[k])) for k in K] for j,w in K.items()])
print(np.linalg.norm(T,2)**2,np.linalg.norm(T,'fro')**2)
