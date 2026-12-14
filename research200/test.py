from itertools import product
from math import sqrt
K={p:9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
S=sum(map(sqrt,K.values()))
print('S',S)
h=32
for _ in range(15):
 a=S*S/(6495+61.5*h)
 h=sqrt(8*(123-.9514*a))
print(a,h,(S-9)/sqrt(6495+61.5*h))
for k,v in K.items():
 if v==0 or tuple(sorted(map(abs,k)))!=k:continue
 d=[(u,K[j]) for i,u in K.items() if (j:=tuple(-a-b for a,b in zip(i,k))) in K]
 M=sum(2*(u-w)**2 for u,w in d)
 print(v,k,M,sqrt(M/v),sum(2*(u-w)**2*(u+w+2) for u,w in d)/M)
