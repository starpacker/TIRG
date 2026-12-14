from pathlib import Path
import numpy as np
from scipy.special import expit
for n in [4,16,64]:
 a=np.load(Path(__file__).with_name(f'data{n}.npy'))
 w=expit(a[:,1,0]-a[:,0,0])
 assert ((w>0)&(w<1)).all()
 p=a[:,0,1:]*(1-w[:,None])+a[:,1,1:]*w[:,None]
 print(n,w.min(),w.max(),np.mean(((p[:,0]-p[:,1])/p.sum(1))**2)**.5)
