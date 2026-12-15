"""Two exact radial checks on a scalar Schur relaxation."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from collections import Counter
from math import prod
r=F("2.670105867352688")
cnt=Counter(sum(j*j for j in v) for v in product(range(-3,4),repeat=3) if 0<sum(j*j for j in v)<=9)
shell=sorted(cnt)
q={i:r+9*i for i in shell}
a={i:cnt[i]//2 for i in shell}
assert sum(a.values())==61
def basis(n):
 return [Counter(z) for z in combinations_with_replacement(shell,n)]
def norm(k):
 # scaled generalized Laguerre = (-1)^n * L_n^(alpha-1)(S/2)
 return prod(prod(F(a[i]+j,j+1) for j in range(n)) for i,n in k.items())
def rate(k):return sum(2*q[i]*k[i] for i in shell)
def limit():
 import numpy as np
 low=basis(2); high=basis(3)
 J=[[F() for k in low] for l in high]
 for i,l in enumerate(high):
  for s in l:
   j=low.index(l-Counter([s]))
   J[i][j]=l[s]*(q[s]+r)/(2*q[s])
 M=np.array(J,float)*np.sqrt(np.array([float(norm(l)/rate(l)) for l in high]))[:,None]
 w=np.array([float(norm(k)) for k in low])
 v=np.linalg.eigh(M.T@M/np.sqrt(w[:,None]*w[None,:]))[1][:,-1]/np.sqrt(w)
 v=[round(1e6*z) for z in v]
 raw=sum(norm(l)*sum(t*x for t,x in zip(row,v))**2/rate(l) for l,row in zip(high,J))
 den=sum(norm(k)*x*x for k,x in zip(low,v))
 print('infinite x necessary eta >=',float(12*raw/(r*den)),flush=True)
 assert 12*raw>F('1.11')*r*den
def radial():
 V=sum(cnt[i]/q[i] for i in shell)
 D=6*sum(cnt[i]*q[i] for i in shell)/122
 S=122+12
 S2=S*S+4*(4*64+3*63)
 P=-123*(r-1)/2+((r-1)/2+123*V/(4*122))*S-V*S2/(4*124)
 eta=1-(P+r/2+1)/D
 print('x=0 radial high Rayleigh quotient',float(eta))
 assert eta<F('1.03')
if __name__=='__main__':limit();radial()
