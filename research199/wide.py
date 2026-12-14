from pathlib import Path
import sys,json,time
here=Path(__file__).resolve().parent
base=here.parent/'research053'
exec((base/'run.py').read_text().split('def main')[0])
from full import *
here=Path(__file__).resolve().parent
hist=2.28/2.68*(1-.99732**host.arange(64))
center=hist[-1]/2
rad=host.array([center,.55,1.45,2.7,4.])
node=center+host.r_[rad,-rad]
weights=host.abs(host.array([host.prod((hist[:,None]-host.delete(node,i))/(x-host.delete(node,i)),axis=1) for i,x in enumerate(node)]).T)
ratio=host.abs(host.prod(hist[:,None]-node,axis=1))*25/(25-center)/host.prod(625-rad**2)
src=(base.parent/'research051/gpu.py').read_text().split('def evaluate')[1].split('if __name__')[0]
exec('def evaluate'+src.replace('12','20').replace(',6',',10'))
src=(base.parent/'research052/cost.py').read_text().split('def cost')[1].split('if __name__')[0]
exec('def cost'+src.replace('2,6)','2,10)').replace('+4.8','+26').replace('+16)','+80)').replace('asnumpy(8*','asnumpy(2*').replace('*128.**(-6)/(1-1/128)','').replace('1e-10+np.repeat(err,2)[:,None,None]','1e-9+np.repeat(err,2)[:,None,None]*ratio'))
np=host
if __name__=='__main__':
 dev=np.load(base.parent/'research051/dev.npy')
 t=time.time()
 out=np.concatenate([cost(cp.asarray(x)) for x in np.split(dev,32)])
 print(time.time()-t, np.maximum.accumulate(out,axis=1).mean(),flush=True)
 np.savetxt(here/'cost.csv',out,delimiter=',')
