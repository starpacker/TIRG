from pathlib import Path
import numpy as np
from scipy.special import softmax
R,_,L,M,T,B=np.load(Path(__file__).with_name('weights.npz'))['data'].transpose(2,0,1)
p=np.exp(-M)*np.cosh(L)
q=np.exp(-B)*np.cosh(T)
ix=np.arange(32)^23
assert np.allclose(R,R[:,ix],atol=1e-8,rtol=0)
assert np.allclose(p,p[:,ix],atol=1e-10,rtol=0)
assert np.allclose(q,q[:,ix],atol=1e-10,rtol=0)
w=softmax(R[:,:16],axis=1)
print('live',np.isfinite(R[:,:16]).sum(1),'participation',1/(w*w).sum(1))
print('largest',w.max(1))
