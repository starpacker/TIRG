import numpy as np
from pathlib import Path
from scipy.special import softmax
d=np.load(Path(__file__).with_name('weights.npz'))
R,V,L,M,T,B=d['data'].transpose(2,0,1)
p=np.exp(-M)*np.cosh(L)
q=np.exp(-B)*np.cosh(T)
w=softmax(R+np.log(p+q),axis=1)
s=(p-q)/(p+q)
phase=d['phase']
sign=np.rint((phase[:,0]*phase[:,2]*phase[:,1].conj()**2).real)
for j in range(8):
 a=w[j]
 t=s[j]
 x=a@sign
 m=a@t
 y=a@(t*sign)
 cond=(m+sign*y)/(1+sign*x)
 loss=a@((t-cond)**2)
 assert abs(a@(t*t)-m*m-(y-x*m)**2/(1-x*x)-loss)<1e-14
 K=lambda u:2*u*np.arctanh(u)
 print(j,x,m,y,(y-m*x)**2/(1-x*x),a@K(t),a@K(cond),K(m))
