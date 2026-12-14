from pathlib import Path
import numpy as np
z=np.load(Path(__file__).resolve().parents[1]/'research197/clocks.npy')
for x,c in zip(z.T[:2],[.014,.023]):
 y=np.minimum(x,c)
 print(-c*np.expm1((np.log1p(-y/c).sum()+np.log(.0002))/len(y))+1e-9)
