import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research220/run.py').read_text().split('records=[]')[0])
from numpy.polynomial import Chebyshev as Ch
def values(x,pr,t,c):
 a=x.copy()
 a[:,0,0,0]+=c
 w=pr.copy()
 w[:,0,0,0]+=c
 b,F,H=mix_front(a)
 m,G,J=mix_front(w)
 u=w-a[:-1]-d*b[:-1]
 v=a[:-1]-w-d*m
 A=H[:-1]-J+(dot(u,u)-dot(v,v))/(4*d)
 v[~t]=u[~t]
 return np.r_[A,-H[0]-dot(u,u).sum()/(4*d),g*dot(F[:64],u[:64]).sum()/2,g*dot(F[49:],v[48:]).sum()/2]
C=np.array([x[0,0,0].real for X,*_ in paths for x in X])
assert max(abs(C))<4
np.savetxt(here/'centers.txt',C)
print(C)
