import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
x=np.array([np.vstack([np.loadtxt(here/f'film{i}.txt'),np.loadtxt(here/f'full{i}.txt')[0]]) for i in range(8)])
print(x[:,:,2].mean(0))
print(x[:,-1,0])
print(np.max(abs(x[:,0,1]-x[:,-1,1])))
