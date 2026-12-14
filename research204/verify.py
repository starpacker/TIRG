from pathlib import Path
import numpy as np,json
here=Path(__file__).resolve().parent
log=0
count=0
for j in range(96):
 def load(k):
  return np.load(here.parent/f'research{k:03d}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
 a=load(53)
 b=np.random.default_rng(0)
 b.bit_generator.state=json.loads(a['before'].item())[2]
 p=a['probs']
 s=np.minimum(1,8*p)
 r=b.random(len(p))
 v=np.zeros(len(p))
 gain=v.copy()
 def value(mat):return np.mean(np.stack([mat[:,:j].max(1) for j in range(1,65)]),0)
 for k in (53,161,176):
  rec=load(k)
  i=rec['select'] if k==53 else rec['rows']
  v[i]=np.minimum(s[i],2.4*value(rec['vals']))
 assert np.array_equal(v>0,r<s)
 d=load(204)
 i=d['rows']
 assert np.array_equal(r<p,np.isin(np.arange(len(p)),i))
 gain[i]=np.maximum(0,v[i]-2.4*value(d['vals']))
 count+=len(i)
 z=1-v/s+gain/p
 log+=np.log(z).sum()
u=-np.expm1((log-np.log(1000))/393216)/2.4
print(count,u)
assert count==10420 and abs(u-.000017415405326115)<1e-14
