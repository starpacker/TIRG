import sys, os
from pathlib import Path
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'duality'))
from odd import *
from scipy.special import ndtr
def rows(fn,rng,m,copies):
 x=aux(rng,m)/np.sqrt(q)
 ux,_,_,G,_,F,_=fn(x,x)
 w=np.exp(.5*(q[61]-1)*norm(x)-ux)
 X=score(x)
 H=norm(((1-a)/h*x-G))*h/4
 L=norm(F)*h/4
 L2=[]
 for i in range(copies):
  e=np.sqrt(v)*aux(rng,m)
  d1=moments(x,a*x+e,fn,X)
  d2=moments(x,a*x-e,fn,X)
  L2.append((d1+d2)/2)
 return w,H,L,np.stack(L2,1)
if __name__=='__main__':
 from time import time
 t=time()
 tmp,fn=force.prepare()
 rng=np.random.default_rng(59123113)
 copies=4
 w,H,L,d=[np.concatenate(z) for z in zip(*(rows(fn,rng,64,copies) for _ in range(int(sys.argv[1]))))]
 print('n',len(w),'seconds',time()-t)
 weight=np.gradient(T.astype(float));weight[-1]+=.5;weight[0]+=.5
 weight/=weight.sum()
 W=w/w.mean()
 def qnt(u):return np.quantile(u,[0,.1,.5,.9,.99,.999,1],0)
 print('gamma weights, correction clocks',qnt(np.stack((W,H,L),1)))
 print('single',qnt(np.sqrt(W[:,None]*np.sum(d[:,0]**2*weight,-1))))
 print('single mean sq',W@(d[:,0]**2@weight)/len(W))
 obs=W[:,None]*((d.sum(1)**2-(d**2).sum(1))@weight)/(copies*(copies-1))
 print('prod',qnt(obs),'mu se',obs.mean(0),obs.std(0)/np.sqrt(len(W)))
