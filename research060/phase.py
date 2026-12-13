from mpmath import iv
from itertools import permutations
iv.dps=48
R=iv.mpf
ks=[(1,0),(1,2),(-1,-1),(-1,-1)]
def q(k):return 1+9*sum(a*a for a in k)
def dot(k,l):return sum(a*b for a,b in zip(k,l))
def add(k,l):return tuple(a+b for a,b in zip(k,l))
Q=sum(map(q,ks))
def integ(o,t):
 return ((1-iv.exp(-Q*t))/Q-(iv.exp(-o*t)-iv.exp(-Q*t))/(Q-o) if Q!=o else (1-iv.exp(-Q*t))/Q-t*iv.exp(-Q*t))/o
def calc(t):
 ans=R(0)
 for i,j in permutations(range(4),2):
  p=add(ks[i],ks[j])
  if q(p)>82:continue
  a,b=[ks[k] for k in range(4) if k not in (i,j)]
  coeff=-18*(dot(p,a)*q(b)+dot(p,b)*q(a)+dot(a,b)*q(p))
  o=q(p)+q(a)+q(b)
  weight=R(18*dot(ks[j],p)*coeff)/(q(ks[j])*q(p)*q(a)*q(b))
  ans+=weight*integ(o,t)
  print(i,j,p,o,float(weight.mid))
 return ans
raw=(calc(R('.064'))-calc(R('.048')))/2
norm=iv.exp(2)/2*iv.sqrt(10*46)*19
for k in [10,19,19,46]:norm/=R('1.5')
norm/=R('1.5')**3
print('noiseless normalized',raw*norm,'scaled',raw*norm/2500)
lo=hi=norm*0+iv.exp(2)/2*iv.sqrt(10*46)*19
for k,n in zip([10,19,46],[2,3,2]):
 lo=lo/(R('1.5')+k*R('.001')/2)**n
 hi=hi/R('1.5')**n
print('raw',raw,'noisy range',raw*lo/2500,raw*hi/2500)
