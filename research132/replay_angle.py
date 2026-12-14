from pathlib import Path
import numpy as np,json,sys
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
from scipy.special import betaincinv
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'research053'))
import replay
K=np.stack(np.meshgrid(fftfreq(13)*13,fftfreq(13)*13,rfftfreq(13)*13,indexing='ij'))*3
k2=(K**2).sum(0)
weight=(1+(K[2]>0).astype(float))*(k2<81.5)
params=dict(axes=(-3,-2,-1),norm='forward',workers=4)
raw=[]
reference=np.load(root/'research054/values.npz')['W']
for j in range(96):
 with np.load(root/'research053'/('block%03d.npz'%j)) as b:
  replay.g.bit_generator.state=json.loads(b['before'].item())[0]
  ids=b['ids']
  for start in range(0,int(b['total']),1024):
   x=replay.sample(min(1024,int(b['total'])-start))
   z=x[ids[(ids>=start)&(ids<start+len(x))]-start]
   if not len(z):continue
   R=(abs(z)**2*(1+k2)*weight).sum((1,2,3))
   f=(irfftn(1j*K*z[:,None],s=(13,13,13),**params)**2).sum(1)
   W=(f*f).mean((1,2,3))*1e-7
   F=np.sqrt((abs(rfftn(f,**params))**2*weight).sum((1,2,3)))
   assert np.max(abs(W-reference[len(raw):len(raw)+len(W)]))<1e-14
   assert np.all(F*F<=W*1e7+1e-9)
   raw.extend(F/R)
 assert len(raw)==4096*(j+1)
 print(j,flush=True)
T=np.array(raw)
np.savez_compressed(here/'raw.npz',T=T)
with open(here/'counts.csv','w') as out:
 for i in range(100,181):
  k=int(sum(T>i/100-1e-9))
  print(i,k,betaincinv(k+1,len(T)-k,1-.007/81),sep=',',file=out)
