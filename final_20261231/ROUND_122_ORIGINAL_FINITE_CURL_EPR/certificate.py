"""Exact finite-lattice positive total EPR lower bound from genuine stationary identities.
Integer geometry and directed rational square roots. No data or model integration."""
import numpy as np
from fractions import Fraction as F
from math import isqrt
import json
scale=10**9

def sqrt_low(x):
    return F(isqrt((x*scale*scale).numerator//(x*scale*scale).denominator),scale)
def sqrt_hi(x):
    return sqrt_low(x)+F(1,scale)
rows=[]
for R in range(3,9):
    keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R],dtype=np.int64)
    K=np.sum(keys**2,axis=1);N=len(K);V=R**3;n=F(N,V);assert n<=5
    num=[]
    for k in keys:
        K2=np.sum((keys-k)**2,axis=1);m=K2<=R*R;num.append(int(np.sum((K[m]-K2[m])**2)))
    W=[F(j,N*R**4)for j in num];wmax=max(W);ss=sum(sqrt_low(w)for w in W)
    # Hodge/Fisher trace upper using z<13 on entire beta window; Q<149 by virial.
    kbar=F(int(K.sum()),N*R*R);C=9*kbar+F(13,6);S2=V*N*C
    UL=ss*ss/S2;Q=F(149);M=F(16);a2=F(972,10000)
    # Monotonicity of U-C sqrt(U) from U_L holds if correction < U_L (stronger than needed).
    corr=sqrt_hi(Q*wmax*UL)/(4*M);assert corr<UL
    den=1+M*sqrt_hi(C/n)
    lower=a2*(UL-corr)**2/den**2
    assert lower>F(1,10**9)
    rows.append({'R':R,'N':N,'Wmax':str(wmax),'sum_sqrt_lower':str(ss),'U_lower':str(UL),'clip_correction_upper_at_UL':str(corr),'den_upper':str(den),'sigma_lower_fraction':str(lower),'sigma_lower_floor_1e12':int(lower*10**12),'sigma_lower_floor_1e9':int(lower*10**9)})
print(json.dumps(rows,indent=2))
