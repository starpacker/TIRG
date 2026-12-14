import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
A=np.loadtxt(here/'table.txt')
assert np.max(abs(A-np.loadtxt(here.parent/'research139/table.txt')))<1e-10
res=[]
for i,row in enumerate(A):
 x=np.loadtxt(here/f'edges{i}.txt')
 j=np.where(np.diff(x[:,2])<0)[0]
 assert len(j)==1
 k=x[:,-1]
 assert np.max(abs(k-(abs(x[:,4]-x[:,5])-abs(x[:,4]+x[:,5])).clip(min=0)/4))<1e-14
 a,b=k[:j[0]+1],k[j[0]+1:]
 part=(b.sum()-a.sum())*(1-2*row[1])
 res.append([i,len(a),len(b),sum(a>0),sum(b>0),part,row[6],row[6]-part])
x=np.array(res)
print(x)
print('rms',np.sqrt(np.mean(x[:,5:]**2,axis=0)))
print('switches',x[:,3:5].sum(),'accepted',x[:,1:3].sum())
