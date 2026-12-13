from kernel import *
from scipy.fft import rfftn
from scipy.special import log_ndtr
from parity_reference import n,mask,ax,W
# unused Fourier subspaces. cos(pi*i)cos(pi*j)cos(pi*k) translates by (7,7,7)
p=np.indices((14,)*3)
mod=(-1.)**p.sum(axis=0)
fullmask=sum((np.minimum(i,14-i))**2 for i in p)<=9
assert not np.any(fullmask&np.roll(fullmask,(7,7,7),(0,1,2)))
assert not fullmask[7,0,0] and not fullmask[0,7,7]
rng=np.random.default_rng(618107)
base=np.load('anchor.npz');v=base['var']
for batch in range(2):
 x,_=gibbs(rng,4);G=rng.choice([-.02,.02],size=4);o=rng.choice([False,True],size=4)
 fine=x.copy();coarse=[];refined=[];acc=np.zeros((2,4));mx=0
 for j in range(112):
  raw=rng.normal(size=(4,14,14,14))*14**1.5
  u=np.log(rng.uniform(size=4))
  if j>=64:continue
  z=fft(raw);w=fft(raw*mod);u2=log_ndtr(rfftn(raw,axes=ax,norm='forward')[:,7,0,0].real)
  a=(z+w)/np.sqrt(2);b=(z-w)/np.sqrt(2)
  assert abs((a+b)/np.sqrt(2)-z).max()<1e-12
  x,i,y,_=step(x,z,u,.001,G)
  acc[0]+=i
  for zz,uu in [(a,u),(b,u2)]:
   fine,i,y,_=step(fine,zz,uu,.0005,G);acc[1]+=i
   mx=max(mx,np.sqrt(dot(y,y)).max())
  if j+1 in (48,52,56,60,64):
   coarse.append(x[(slice(None),*ix)])
   refined.append(fine[(slice(None),*ix)])
 coarse=np.stack(coarse,axis=1);refined=np.stack(refined,axis=1)
 for _ in range(2):rng.normal(size=coarse.shape)
 diff=np.max(abs(np.where(o[:,None,None],coarse[:,::-1],coarse)-base['films'][4*batch:4*batch+4]))
 assert diff<1e-11 and mx<30
 print('batch',batch,'max restored error',diff,'accepted',acc.tolist(),'max radius fine',mx)
 cost=np.sum(abs(coarse-refined)**2/v,(1,2))
 print('coupling costs, NOT marginal KL',cost.tolist())
