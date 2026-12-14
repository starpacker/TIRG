import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research199'))
import wide
from wide import *
here=Path(__file__).resolve().parent
signed=host.array([host.prod((hist[:,None]-host.delete(node,i))/(x-host.delete(node,i)),axis=1) for i,x in enumerate(node)]).T
import gpu
ns=dict(vars(gpu))
for code in [gpu.part,gpu.other]:
 code=code.replace('np.sqrt(2*np.pi)','math.sqrt(2*math.pi)').replace(' return rms',' return rms,offset+mean')
 exec(code,ns)
src=(base.parent/'research051/gpu.py').read_text().split('def evaluate')[1].split('if __name__')[0]
src=src.replace('12','20').replace(',6',',10').replace(' M=calc',' M,m=calc').replace(' T=second',' T,t=second').replace('[M,T]','[M,T,m,t]').replace('batch,2,10,2','batch,2,10,4').replace('batch*2,20','batch*2,40')
ns['node']=node
exec('def evaluate'+src,ns)
evaluate=ns['evaluate']
src=(base.parent/'research052/cost.py').read_text().split('def cost')[1].split('if __name__')[0]
src=src.replace('2,6)','4,10)').replace('+4.8','+26').replace('+16)','+80)').replace('asnumpy(8*','asnumpy(2*').replace('*128.**(-6)/(1-1/128)','').replace('1e-10+np.repeat(err,2)[:,None,None]','1e-9+np.repeat(err,2)[:,None,None]*ratio')
src=src.replace('raw@weights','raw[:,:2]@weights').replace(' s=np.tile',''' m,t=(np.abs(raw[:,2:]@signed.T)+1e-9+np.repeat(err,2)[:,None,None]*ratio).transpose(1,0,2)
 dm=np.minimum(M,(M+m)/2)
 dt=np.minimum(T,(T+t)/2)
 s=np.tile''')
src=src.replace('(z+M)*np.log1p(M/z)-M','(z+dm)*np.log1p(dm/z)-dm').replace('+T*np.log1p(M/z)','+dt*np.log1p(dm/z)').replace('+(1+np.minimum(T/l','+(dm/M)**2*(1+np.minimum(dt/l')
exec('def cost'+src)
if __name__=='__main__':
 dev=np.load(base.parent/'research051/dev.npy')
 t=time.time()
 out=np.concatenate([cost(cp.asarray(x)) for x in np.split(dev,32)])
 ref=np.loadtxt(base.parent/'research199/cost.csv',delimiter=',')
 assert (out<=ref+1e-12).all()
 print(time.time()-t,np.maximum.accumulate(out,axis=1).mean())
 np.savetxt(here/'cost.csv',out,delimiter=',')
