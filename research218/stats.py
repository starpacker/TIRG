from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
x=np.stack([np.loadtxt(here/f'film{i}.txt') for i in range(8)])
assert (x[:,:,1]==[1,2,4,8]).all()
print(x[:,:,-1].mean(0))
r=np.concatenate([np.loadtxt(here/f'radial{i}.txt') for i in range(8)])
print(r.shape,r[:,0].min(),r[:,1].max())
