# Independent vectorized upper check using d<=1 only for fourth derivative,
# direct regrouping into opposite pair momenta for ordered quadruples.
from pathlib import Path
import numpy as np
exec((Path(__file__).resolve().parents[1]/'research023/independent.py').read_text().split('M=sum(ceil')[0])
P=np.array(list(K),dtype=np.int64)
Q=np.array(list(K.values()),dtype=np.int64)
G=9*P@P.T
ok=Q[:,None]+Q[None,:]+2*G<=83
A=G*ok
B=A+4*ok
H=0
for i,q in enumerate(map(int,Q)):
 terms=[F(int(t)*d[j],q*K[j]*grid) for t,j in zip(B[i]**2-A[i]**2,K)]
 H+=(8*max(sum(max(t,0) for t in terms),-sum(min(t,0) for t in terms))+F(48*abs(q-5)+384,100*q))**2
groups=defaultdict(list)
for i,j in product(range(len(P)),repeat=2):groups[tuple(P[i]+P[j])].append((i,j))
T=0
for n,L in groups.items():
 i,j=np.array(L).T[:,:,None]
 k,l=np.array(groups[tuple(-x for x in n)]).T[:,None,:]
 def val(Z):return Z[i,j]*Z[k,l]+Z[i,k]*Z[j,l]+Z[i,l]*Z[j,k]
 N=64*(val(A)-val(B))**2
 D=Q[i]*Q[j]*Q[k]*Q[l]
 assert N.max()<9*10**10
 T+=sum(map(int,((N*10**7+D-1)//D).ravel()))
v=(H+F(T,6*10**7))/(2*10**14)
print(float(H),T,float(v))
assert v<F('5.132e-9')
from decimal import Decimal as R,getcontext
getcontext().prec=50
x=y=b=c=R(0)
for n in range(64):
 a=R('.00228')*n
 u=a/R('.16')
 m=R('1.0005')*(R('.000466')+u*((R('.000067')**2+R('5.132e-9')).sqrt()-R('.000067'))/2)+R('.0002001')*(a**3/R('.12'))**2
 s=R('1.0005')*(R('3.8e-8').sqrt()+u*R('5.132e-9').sqrt())
 w=m*m+s*s
 t=min(x,m*(y/w).sqrt())
 y+=12*(m*t+s*(y-t*t).sqrt()+w)
 x+=2*m
 b+=R('3.37')*a**4/16000
 c+=2*(w.sqrt()*R('4.26')/16000).sqrt()*a*a
z=(y/x).sqrt()
D=x/2-x*x/y*((z.exp()+(-z).exp())/2).ln()+b+x.sqrt()*c
print(x,y,D)
assert D<R('.001843')
