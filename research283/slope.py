import sys
from pathlib import Path
here=Path(__file__).parent
sys.path.insert(0,str(here.parent/'research204'))
import new
from new import *
here=Path(__file__).resolve().parent
code=gpu.part.replace('np.sqrt(2*np.pi)','math.sqrt(2*math.pi)').replace('def calc','def previous').replace(' m=x+d*V',' m=x+d*mix_front(x)[0]').replace(' return rms',' return rms,offset+mean')
exec(code,ns)
v=(base.parent/'research051/gpu.py').read_text().split('def evaluate')[1].split('if __name__')[0]
print(v)
v=v.replace('12','20').replace(',6',',10').replace(' M=calc',' M,m=calc').replace(' T=second',' T,t=second').replace('[M,T]','[M,T,m,t,H,h]').replace('batch,2,10,2','batch,2,10,6').replace('batch*2,20','batch*2,60').replace(' return cp.stack',' H,h=previous(z,a,b,s[:,None,None,None])\n return cp.stack')
exec('def evaluate'+v,ns)
evaluate=ns['evaluate']
body=new.src.replace('4,10)','6,10)').replace('raw[:,2:]','raw[:,2:4]')
body=body.replace(' D=K+chi*M+',""" prev=raw[:,4]@weights.T+1e-9+np.repeat(err,2)[:,None]*ratio
 cross=np.abs((raw[:,5]-raw[:,2])@signed.T)+2e-9+2*np.repeat(err,2)[:,None]*ratio
 D=K+np.minimum(chi*M,(chi*np.minimum(M,prev)+cross)/2)+""")
body=body.replace('M*M*(np.exp(2*np.sqrt(5*t2))','M*M*(np.minimum((prev/M)**2,np.exp(2*np.sqrt(5*t2)))')
exec('def cost'+body)
if __name__=='__main__':
 print(body)
 dev=host.load(base.parent/'research051/dev.npy')
 t=time.time()
 out=host.concatenate([cost(cp.asarray(x)) for x in host.split(dev,32)])
 ref=host.loadtxt(base.parent/'research204/cost.csv',delimiter=',')
 print(time.time()-t,host.max(out-ref),host.maximum.accumulate(out,axis=1).mean(),host.maximum.accumulate(ref,axis=1).mean())
 host.savetxt(here/'cost.csv',out,delimiter=',')
