import numpy as np,json
from pathlib import Path
d=np.load(Path(__file__).with_name('repaired_coupled_levels_202612270578.npz'))
def stat(A):
 n=len(A);mu=A.mean(0);v=mu[1]-((A[:,0].sum())**2-(A[:,0]**2).sum())/(n*(n-1));q=v/mu[2];return np.array([v,q,np.sqrt(q-1)/(2*np.pi)])
res={}
for k in ['H','HC']:
 A=d[k];n=A.shape[1];pt=stat(A[1])-stat(A[0]);jj=np.array([stat(np.delete(A[1],i,axis=0))-stat(np.delete(A[0],i,axis=0))for i in range(n)])
 se=np.sqrt((n-1)/n*np.sum((jj-jj.mean(0))**2,axis=0));res[k]=dict(delta=pt.tolist(),jackknife_SE=se.tolist())
print(res);Path(__file__).with_name('repaired_coupled_ratio_jackknife.json').write_text(json.dumps(res,indent=2)+'\n')
