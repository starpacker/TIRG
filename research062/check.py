import numpy as np
r=np.random.default_rng(62)
for n in (3,9,47):
 H=r.uniform(size=(n,n));H+=H.T
 pi=H.sum(1)/H.sum()
 P=H/H.sum(1)[:,None]
 K=P*r.uniform(.4,1.6,size=P.shape)
 K/=K.sum(1)[:,None]
 W=K/P
 v=r.normal(size=n)
 a,b=r.normal(size=(2,n))+1j*r.normal(size=(2,n))
 u=np.array([np.linalg.matrix_power(K,j)@a for j in range(17)])
 t=np.array([np.linalg.matrix_power(K,j)@b for j in range(17)])
 m=(pi*v@(a*t[16]-b*u[16]))/2
 J=v[:,None]*W-v[None,:]*W.T
 cost=lambda f,g:np.sum((pi[:,None]*P*J)*(f[:,None]*g[None,:]-f[None,:]*g[:,None]))/4
 c=sum(cost(u[j],t[15-j]) for j in range(16))
 assert abs(m-c)<1e-12
 print(n,abs(m-c))
