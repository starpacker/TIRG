"""Sampled required budgets under the revised scalar envelope."""
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
d=np.load(here/'curves.npz')
x=d['x'];v=d['U'][:,:,1:].min(2)
U=2.15+2.31*x-.716*x*x+.036*x**3-.052*x**4
for k in [3,3.5,4,4.5,5,5.5,6,6.5,7]:
 j=abs(x)<=k
 a=U[j,None]-v[j]
 i=np.where(a.min(0)>0)[0][0]
 print('radius, points, tested rate, minimum sampled vacuum margin',k,sum(j),d['eta'][i],a[:,i].min())
 if k==3:assert i==0 and a[:,0].min()>.12
