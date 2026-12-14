import numpy as np
from pathlib import Path
v=np.loadtxt(Path(__file__).with_name('test.txt'),encoding='utf-16').reshape(8,2,4)
print('rms',np.mean(v[:,1,2:]**2,axis=0)**.5)
print('change',np.max(abs(v[:,1,2:]-v[:,0,2:]),axis=0))
print(v[:,1,2:])
