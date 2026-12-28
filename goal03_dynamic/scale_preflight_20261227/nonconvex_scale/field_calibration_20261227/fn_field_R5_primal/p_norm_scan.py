from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent.parent/'fn_field_R5_density'))
from nested_BL import *
import numpy as np
from scipy.signal import fftconvolve
R=float(r);U0=float(u);a=2.9078145815721927;Z=1414.740410065676
def rough(p,c,dx=.002):
 A=((p-1)*a+c-p*R)/2;U=p*U0/24;G=A*A/(4*U)
 x=np.arange(-40,40+dx/2,dx);v=A*x*x-U*x**4-G
 prev=10**9
 for cut in (81,45,27,18,9,0):
  s=[1/(k+c)for k in K if cut<k<=prev];prev=cut;m=sum(s);lam=max(s)/m
  g=np.exp(-x*x/(2*m))/np.sqrt(2*np.pi*m)*dx
  w=fftconvolve(np.exp(lam*v),g,'same');v=np.log(np.clip(w,1e-300,1))/lam
 z=np.sum(np.exp(v-c*x*x/2))*dx*np.sqrt(c/(2*np.pi))
 logD=(.5*sum(np.log((k+a)/(k+c))for k in K)+G+np.log(z))/p-np.log(Z)
 return logD
for p in [3,4,6,8]:
 rows=[(rough(p,c),c)for c in [.5,.8,1.,1.2,1.5,1.8,2.,2.3,2.5,3.,3.5,4.,5.]]
 print(p,sorted(rows)[:4],flush=True)
