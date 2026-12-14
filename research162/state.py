import numpy as np,json,sys
from pathlib import Path
from scipy.fft import irfftn,rfftn,fftfreq,rfftfreq
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'research053'))
import replay
K=np.stack(np.meshgrid(fftfreq(13)*13,fftfreq(13)*13,rfftfreq(13)*13,indexing='ij'))*3
q=1+(K*K).sum(0)
wt=(q<82.5)*(1+(K[2]>0).astype(float))
params=dict(axes=(-3,-2,-1),norm='forward',workers=3)
def inv(x):return irfftn(x,s=(13,13,13),**params)
def freq(x):return rfftn(x,**params)*(wt>0)
def norm(x):return np.sqrt((wt*abs(x)**2).sum((1,2,3)))
def vals(z):
 x=inv(z)
 X=x.reshape(len(z),-1)
 u=freq(x**3)/6
 G=z*q+u
 F=freq((inv(1j*K*z[:,None])**2).sum(1))
 e=np.zeros_like(z)
 e[:,0,0,0]=1
 ns=[(X**j).mean(1)**(1/j) for j in [2,4,6,8]]
 return np.array(ns+[abs(X).max(1),norm(G),norm(q*G),norm(q*z),norm(.02*F-2.28*e),norm(1.68*e-freq(x*x)/2),norm(F),norm(z*np.sqrt(q-1))]).T
for j in range(96):
 target=here/f'state{j:03}.npy'
 if target.exists():continue
 old=np.load(root/'research053'/f'block{j:03}.npz')
 replay.g.bit_generator.state=json.loads(old['before'].item())[0]
 ids=old['ids']
 raw=[]
 for start in range(0,int(old['total']),1024):
  x=replay.sample(min(1024,int(old['total'])-start))
  z=x[ids[(ids>=start)&(ids<start+len(x))]-start]
  if len(z):raw.extend(vals(z))
 assert len(raw)==4096
 np.save(target,raw)
 print(j,flush=True)
