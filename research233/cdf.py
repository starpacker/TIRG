from pathlib import Path
import numpy as np
a,b,_,_=np.load(Path(__file__).resolve().parents[1]/'research197/clocks.npy').T
v=np.sort(np.maximum(a,b)*1e6)
assert 401*np.exp(-2*len(a)*.0045**2)<.0001
for k in range(200,401):
 c=np.maximum(np.searchsorted(v,np.arange(k),side='left')*10000//len(v)-45,0)
 print(k,int(c@(2*(k-np.arange(k))-1)))
