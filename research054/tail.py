from pathlib import Path
import numpy as np,time,json,sys
from scipy.fft import irfftn,fftfreq,rfftfreq
from scipy.special import betaincinv
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research053'))
import replay
K=np.stack(np.meshgrid(fftfreq(13)*13,fftfreq(13)*13,rfftfreq(13)*13,indexing='ij'))*3
levels=np.arange(6,11)/1000
def run():
 values=[]
 for j in range(96):
  target=root/'research053'/('block%03d.npz'%j)
  while not target.exists():time.sleep(3)
  with np.load(target) as b:
   replay.g.bit_generator.state=json.loads(b['before'].item())[0]
   ids=b['ids']
   for start in range(0,int(b['total']),1024):
    x=replay.sample(min(1024,int(b['total'])-start))
    z=x[ids[(ids>=start)&(ids<start+len(x))]-start]
    if not len(z):continue
    grad=irfftn(1j*K*z[:,None],axes=(-3,-2,-1),s=(13,13,13),norm='forward',workers=3)
    values.extend(1e-7*((grad**2).sum(1)**2).mean(axis=(1,2,3)))
  assert len(values)==4096*(j+1)
  print(j,max(values[-4096:]),flush=True)
 v=np.array(values)
 np.savez_compressed(root/'research054/values.npz',W=v)
 for t in levels:
  k=sum(v>t-1e-10)
  print(t,k,betaincinv(k+1,len(v)-k,.998))
if __name__=='__main__':run()
