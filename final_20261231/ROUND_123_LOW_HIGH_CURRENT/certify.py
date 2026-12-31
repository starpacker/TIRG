"""Exact finite geometry & rational stationary lower of high-current low-field coupling.
No new field simulations or access to confirmatory data."""
from fractions import Fraction as F
import numpy as np, json
rows=[]
a2=F(972,10000)
for R in range(3,9):
    keys=np.asarray([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R],dtype=np.int64)
    K=(keys**2).sum(1);N=len(K);V=R**3;assert F(N,V)<=5
    H=keys[K>=2];KH=np.sum(H**2,axis=1);NH=len(H);nl=6;assert sum(K==1)==nl
    kbar=F(int(K.sum()),N*R*R);Fisher=V*N*(9*kbar+F(13,6))
    sums=[]
    for k in keys[K==1]:
        K2=np.sum((H-k)**2,axis=1); mask=(K2>=2)&(K2<=R**2);sums.append(int(np.sum((KH[mask]-K2[mask])**2)))
    assert len(set(sums))==1 and sums[0]>0
    w=F(sums[0],NH*R**4);x=F(nl*nl,1)/Fisher
    # f=(1+||X_L||²)^(-1/2), E f QL ≥ x^(3/2)/(x+149)^(1/2), M=1
    lower=a2*NH**2*w**2*x**3/(nl*Fisher*(x+149))
    assert lower>0
    rows.append(dict(R=R,N=N,NH=NH,w=str(w),low_power_lower=str(x),sigma_high_lower=str(lower),sigma_high_display=float(lower)))
print(json.dumps(rows,indent=2))
