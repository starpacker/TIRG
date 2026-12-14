from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
from itertools import permutations,product
P=np.stack([np.eye(3)[list(i)]*np.array(s) for i in permutations(range(3)) for s in product([1,-1],repeat=3)])
for i in range(8):
 R,L,M,T,B=np.loadtxt(here/f'film{i}.txt').T
 X=np.column_stack([np.ones(48),P.reshape(48,9)])
 Y=np.stack([L,T],1)
 fit=X@np.linalg.lstsq(X,Y,rcond=None)[0]
 print(i,*np.round(np.r_[Y.mean(0),Y.std(0),np.sqrt(((Y-fit)**2).mean(0)),M.mean(),B.mean()],7))
