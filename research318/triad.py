from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
exec((root/'research259/lead.py').read_text().split('def change')[0])
vec=np.array(list(K))
idx={tuple(x):i for i,x in enumerate(vec)}
a,b,c=np.array([(i,j,idx[tuple(-x-y)]) for i,x in enumerate(vec) for j,y in enumerate(vec) if tuple(-x-y) in idx]).T
Q=1+m+np.array(list(K.values()))
q0=1+m
rate=Q[a]+Q[b]+Q[c]
def kernel(i,j,k):return -9*(vec[i]*vec[j]).sum(1)*Q[k]
F=(kernel(a,b,c)+kernel(b,c,a)+kernel(c,a,b))/3
def make(i):
 t=.001*i
 C=.02*F*(-np.expm1(-rate*t))/rate
 L=.02*np.sum((Q-q0)/Q)*(-np.expm1(-q0*t))
 var=L**2/q0+6*np.sum(C**2/Q[a]/Q[b]/Q[c])
 return C,L-3*np.sum(C[vec[c].__eq__(0).all(1)]/Q[a[vec[c].__eq__(0).all(1)]]),var
coeffs=list(map(make,range(49)))
def coordinates(x):
 i,j,k=vec.T
 return np.where(k>=0,x[:,i,j,abs(k)],x[:,-i,-j,abs(k)].conj())
def trialfn(i,x,kind,a=a,b=b,c=c):
 if not i:return np.ones((len(x),2))
 C,L,V=coeffs[i]
 z=coordinates(x)
 A=((z[:,a]*z[:,b]*z[:,c])@C).real+L*x[:,0,0,0].real
 return 1+A[:,None]*sign+kind*.5*(A[:,None]**2-V)
src=(root/'research316/prefix.py').read_text()
src=src[:src.index('  a=trial')]+'  return trialfn(i,x,trial)\n'+src[src.index(' total=rho'):]
src=src.replace("with_name('weights.npy')","with_name('trial.npy')")
print('basis',m,coeffs[-1][1:])
exec(src)
