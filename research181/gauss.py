from itertools import product
import numpy as np
M=np.array([k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9])
for j in range(3):
 a=np.array([1,j,0])
 p=M[((M-a)**2).sum(1)<=9]
 b=a-p
 q=lambda m:1+9*(m**2).sum(-1)
 dot=lambda a,b:9*(a*b).sum(-1)
 Y=2*dot(p,b)**2/q(p)/q(b)
 Z= -4*dot(p,b)*dot(a,p)/q(a)/q(p)
 print(j,Y.sum(),Z.sum(),abs(Z).sum(),(Y+Z).sum())
