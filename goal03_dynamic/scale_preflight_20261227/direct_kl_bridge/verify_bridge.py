from fractions import Fraction as F
from decimal import Decimal,getcontext
import numpy as np
getcontext().prec=60
def D(x,y):
 return sum(Decimal(a.numerator)/Decimal(a.denominator)*(Decimal((a/b).numerator)/Decimal((a/b).denominator)).ln() for a,b in zip(x,y))
# Finite probability direct-gap and residual upper, exact probability mass and 60-digit log.
P=[F(1,5),F(3,10),F(3,10),F(1,5)]
Q=P[::-1];P=[F(1,8),F(1,4),F(1,2),F(1,8)];Q=P[::-1]
Qt=[q+d for q,d in zip(Q,[F(1,100),-F(1,100),F(1,200),-F(1,200)])]
f=[q/p for q,p in zip(Qt,P)];d=D(Q,Qt);I=D(Q,P);L=sum(Decimal(q.numerator)/Decimal(q.denominator)*(Decimal(a.numerator)/Decimal(a.denominator)).ln() for q,a in zip(Q,f))
assert abs(I-L-d)<Decimal('1e-55')
# Joint hidden data: split 2 hidden outcomes at each visible, Q_* with nontrivial likelihood.
pp=[p*F(h,3) for p in P for h in (1,2)]
tt=[q*F(h,5) for q in Qt for h in (2,3)]
Z=[t/p for t,p in zip(tt,pp)]
z=[Z[i]-f[i//2] for i in range(len(Z))]
assert all(sum(pp[j]*z[j] for j in (i,i+1))==0 for i in range(0,len(z),2))
E=sum(pp[i]*(Z[i]-f[i//2]-z[i])**2/f[i//2] for i in range(len(Z)))
assert E==0 and L<=I<=L+2*d+Decimal('1e-55')
# Exact discrete Gaussian tangent analogue. X_next=A X + xi, O selects first.
A=np.array([[F(3,4),F(1,10)],[F(-1,5),F(2,3)]],dtype=object)
N=5;W=np.array([F(i+1,11)*(-1)**i for i in range(2*N)],dtype=object).reshape(N,2)
H=np.array([F(0),F(0)],dtype=object);U=[];C=[];J=np.zeros((2,2*N),dtype=object)
for i in range(N):
 nx=np.array([F(0),(A@H)[1]+W[i,1]],dtype=object)
 UU=nx-A@H;assert UU[1]==W[i,1];U.extend(UU);H=nx
 J=A@J;J[:,2*i:2*i+2]+=np.eye(2,dtype=int)
 C.append(J[0].copy())
C=np.array(C,dtype=object);UU=np.array(U,dtype=object);WW=W.ravel()
assert all(x==0 for x in C@UU)
assert all((WW-UU)[2*i+1]==0 for i in range(N))
assert np.array_equal(C@WW,C@(WW-UU))
print('Exact finite KL gap and conditional-null residual; exact Gaussian tangent projection all passed.')
