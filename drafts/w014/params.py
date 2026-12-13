import numpy as np
from itertools import product
K=np.array([p for p in product(range(-3,4),repeat=3) if np.dot(p,p)<=9])
q=1+9*(K*K).sum(1)
s=1+9*((K[:,None]+K)**2).sum(2)
r=np.where(s<=82,1/s,0)
U=sum(1/q);w0=sum(1/(q+U/2))
rho=.5*np.sum(np.outer(1/q,1/q)*r)
print(rho,w0,1/(1+w0/2)+rho/3/(1+w0/2)**2)
print('N',sum(1/q**2)-1)
B=9*K@K.T*(s<=82);T=np.sum(B**2/np.outer(q,q),1)
H=sum((8*T)**2)
D=27960389.79
print('C',H,1.6e-7*(H+D/6)/2)
print('C0',sum(8*(1-1/q))*.0001)
print('residual norm^2',.0008*sum(T/(q+2)))
print('output var',.0008*np.sum(B**2/np.outer(q,q)/(s+2)))
