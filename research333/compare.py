from pathlib import Path
import numpy as np
from scipy.special import softmax
root=Path(__file__).resolve().parents[1]
C=np.array([np.load(root/f'research333/control{i}.npy') for i in range(8)])
R=np.load(root/'research320/weights.npz')['data'][:,:16,0]
for k in [1,2,4,8,16]:
 u=np.einsum('ij,ijabcd->iabcd',softmax(R[:,:k],axis=1),C[:,:k])
 norm=np.mean(u.sum(-1)**2,axis=0)**.5
 print(k,norm[1,0,1],norm.min(),np.unravel_index(norm.argmin(),norm.shape))
print(norm)
print('rms terms',np.mean(u[:,1,0,1]**2,0)**.5)
print(u[:,1,0,1].sum(-1))
