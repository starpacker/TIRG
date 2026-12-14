from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research214'))
from new import radial
from scipy.special import gammaincc,poch
import numpy as np
data=np.array([(float(x.mid),float(p.mid)) for x,p in radial.data])
x,p=data.T
for L in range(200,421,20):
 b=.0000128*L**2
 v=sum(2**j*poch(62,j)*gammaincc(62+j,L/2/x)*x**j*(-L)**(4-j)*c for j,c in enumerate([1,4,6,4,1]))
 w=v[0]+p[1:]@np.diff(v)
 a=45*.064
 print(L,b,w,np.sqrt(np.cosh(b)-1),np.sqrt(.0004*5*.064*np.sqrt(w)*(np.exp(3*b)-np.exp(a))/(3*b-a)))
