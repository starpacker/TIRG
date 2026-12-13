from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
src=(root/'research049/cost.py').read_text()
exec(src.replace('out.append(K+b*np.sqrt(V)+D+2*V)','out.append([K+b*np.sqrt(V)+D+2*V,M,T,chi,t2])').split('c=np.array(out)')[0])
v=np.array(out).reshape(512,2,5,64)
C,M,T,chi,t2=v.transpose(2,0,1,3)
deficit=(1+chi)*M+np.minimum(T,chi*np.sqrt(M))
q=np.minimum(1,deficit.sum(1))
cost=C.mean(1)
for a in [.1,.5,1]:
 cap=(2+1/a)/(1+a)
 val=np.minimum(cost,cap*q)
 print(a,'cap',cap,'upper',np.quantile(cap*q.max(1),[0,.5,.99,1]),'activated',sum((val<cost).ravel()))
 print('sums',64*val.max(1).mean(),np.maximum.accumulate(val,axis=1).sum(1).mean())
np.savetxt(here/'deficit.csv',q,delimiter=',')
print('M,T,t2 maxima',M.max(),T.max(),t2.max())
