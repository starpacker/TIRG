from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def load(n):
 a=np.loadtxt(here.parent/f'research{n}/seam.txt')
 return np.column_stack([a[:,1]-a[:,6],a[:,2]-a[:,7]])
x=load(144);y=load(145)
assert np.max(abs(x[:,0]-y[:,0]))<1e-11
z=np.column_stack([x,y[:,1]])
print(z)
print('RMS',np.sqrt(np.mean(z*z,axis=0)))
