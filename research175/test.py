import numpy as np
from itertools import combinations
d=.004
for n in [5,64,512]:
    C=np.exp(-d*np.abs(np.subtract.outer(np.arange(n),np.arange(n))))
    print(n,np.linalg.eigvalsh(C)[-1],1/np.tanh(d/2))
    assert np.linalg.eigvalsh(C)[-1]<=1/np.tanh(d/2)
# Exact Gaussian ANOVA, overlapping interaction windows (symmetric matrix)
n=5
C=np.exp(-d*np.abs(np.subtract.outer(np.arange(n),np.arange(n))))
A=np.fromfunction(lambda i,j:(i+j-4)/(1+abs(i-j)),(n,n))
P=C+np.eye(n)
total=2*np.trace(A@P@A@P)
hidden=2*np.trace(A@C@A@C)
linear=4*np.trace(A@C@A)
# martingale reveal in natural order, conditional variance contributions
inc=4*np.diag(A@C@A)+2*np.diag(A)**2+4*(np.tril(A,-1)**2).sum(axis=1)
print(total,hidden,linear,inc,inc.sum())
assert abs(inc.sum()+hidden-total)<1e-9
assert hidden <= np.linalg.eigvalsh(C)[-1]*linear
