from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
import sys
sys.path.insert(0,str(here.parent/'research222'))
from test import show
rows=[]
for parity in (0,1):
 for i in range(8):
  a=np.load(here/f'p{parity}cell{i}.npz')['data']
  ref=np.load(here.parent/f'research221/cell{i}.npz')['data']
  assert abs(a[0]-ref[0]).max()<1e-9
  w,s=show(a)
  p=np.exp(w-logsumexp(w))
  b=p@s
  K=lambda x:2*x*np.arctanh(x)
  out=[parity,i,len(a),np.isfinite(w).sum(),1/(p@p),p[0],K(s[0]),K(b),p@K(s)-K(b)]
  assert out[-1]>-1e-12
  rows.append(out)
 print(np.round(np.mean(rows[-8:],axis=0),9))
np.savetxt(here/'result.txt',rows)
