from device import cp
import numpy as host,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
np=cp
d=.001
rfftn=cp.fft.rfftn
irfftn=cp.fft.irfftn
fftfreq=cp.fft.fftfreq
rfftfreq=cp.fft.rfftfreq
src=(root/'research047/run.py').read_text()
exec('N=13'+src.split('N=13')[1].split('def calc')[0])
src=(root/'research049/run.py').read_text()
exec('import math'+src.split('import math')[1].split('idx=np.arange')[0])
exec(part.replace('np.sqrt(2*np.pi)','math.sqrt(2*math.pi)'))
exec(other.replace('np.sqrt(2*np.pi)','math.sqrt(2*math.pi)'))
weights=host.loadtxt(root/'research049/weights.csv',delimiter=',')
node=.073*(1+host.cos(host.pi*host.arange(6)/5))
def evaluate(X):
 batch=len(X)
 z=cp.repeat(X,12,axis=0)
 a=cp.tile(cp.asarray(host.r_[-node,node]),batch)
 b=cp.tile(cp.asarray(host.r_[-(node+d*(2.28-2.68*node)),node+d*(2.28-2.68*node)]),batch)
 s=cp.tile(cp.asarray(host.repeat([-1.,1.],6)),batch)
 M=calc(z,a,b,s[:,None,None,None])
 T=second(z,a,b,s[:,None,None,None])
 return cp.stack([M,T],1).reshape(batch,2,6,2).transpose(0,1,3,2).reshape(batch*2,12)
if __name__=='__main__':
 dev=cp.asarray(host.load(root/'research051/dev.npy'))
 ref=host.loadtxt(root/'research049/raw.csv',delimiter=',')[:,4:]
 for batch in (4,16,32):
  v=evaluate(dev[:batch])
  cp.cuda.Stream.null.synchronize()
  t=time.time()
  out=cp.asnumpy(cp.concatenate([evaluate(X) for X in cp.split(dev,len(dev)//batch)]))
  print(batch,time.time()-t,abs(ref-out).max(),flush=True)
  assert abs(ref-out).max()<1e-11
