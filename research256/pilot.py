from pathlib import Path
import numpy as np,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research162'))
from cover import data,compute
X=data()
u=np.concatenate([np.load(root/f'research053/block{j:03}.npz')['probs'] for j in range(96)])
m,t,T=compute(X,0)
for a in (u,m,T,T/u,m/u):
 print(np.quantile(a,[0,.5,.9,.99,.999,1]))
