# Lower-tail test specified before evaluating hinge outputs. Previous research used same static fields.
import numpy as np
from pathlib import Path
a,b,_,_=np.load(Path(__file__).resolve().parents[1]/'research197/clocks.npy').T
v=np.maximum(a,b)
N=len(v)
assert N==393216
# finite family [200..400] in units 1e-6, increments of 10
assert 21*np.exp(-2*N*.004**2)<.0001
for j in range(200,401,10):
 z=np.maximum(0,1-v/(j*1e-6))**2
 print(j,z.mean(),max(0,int(1e14*(j*1e-6)**2*(z.mean()-.004))-1))
