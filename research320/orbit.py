from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
src=(root/'research064/run.py').read_text().replace('root=here.parent','root=here.parent')
prefix=src[:src.index('phase=')].replace("runpy.run_path(str(root/'research020/reflect.py'))","{}")
exec(prefix.split('from parity_reference')[0])
z={'__file__':str(root/'research020/reflect.py')}
exec((root/'research020/reflect.py').read_text().split('for group,')[0],z)
exec(prefix[prefix.index('from parity_reference'):])
from scipy.special import softmax
def orbit(X):
 return (X[:,None]*phase[None]).reshape(-1,*X.shape[1:])
I=np.indices((14,14,8))
r=I[0]%2+2*(I[1]%2)+4*(I[2]%2)
# 1 and 3 are observed. remove translation character 4 by anchoring class 4
gen=[0,2,5,6,7]
bits=sum((r==k)*(1<<j) for j,k in enumerate(gen))
phase=np.array([(-1.)**np.vectorize(int.bit_count,otypes=[int])((bits & j).astype(object)) for j in range(32)])
for j in range(3):assert np.all(phase[:,1,j,0]==1)
exec(src[src.index('data=[]'):src.index('np.savez')].replace('16','32'))
np.savez(here/'weights.npz',data=v)
R,_,L,M,T,B=v.transpose(2,0,1)
p=np.exp(-M)*np.cosh(L)
q=np.exp(-B)*np.cosh(T)
for n in [1,2,4,8,16,32]:
 w=softmax(R[:,:n],axis=1)
 u=(w*(p-q)[:,:n]).sum(1)/2
 print(n,np.mean(u*u)**.5,1/(w*w).sum(1),u)
