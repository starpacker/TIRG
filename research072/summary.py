from trial import *
phase=np.load(here.parent/'research064/weights.npz')['phase']
chi=np.rint((phase[:,0]*phase[:,2]*phase[:,1].conj()**2).real)
def summary(w):
 f=logsumexp(w[:,:2],axis=1)
 r=logsumexp(w[:,2:],axis=1)
 def val(mask):
  a=logsumexp(f[mask]);b=logsumexp(r[mask])
  return np.tanh((a-b)/2)
 return val([0]),val(chi==1),val(chi==-1),val(slice(None))
if __name__=='__main__':
 for i in map(int,sys.argv[1:]):
  for h in [.03,.02]:
   w=np.array([trial(i*16+j,h) for j in range(16)])
   np.savetxt(here/('log%d_%d.txt'%(i,round(h*100))),w)
   print(i,h,*summary(w),flush=True)
