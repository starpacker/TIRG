from pathlib import Path
import numpy as np
def ex(t):
 t=np.maximum(t,-290)/4096
 assert t.max()<.01
 u=1.
 for n in range(10,0,-1):u=1+(t/n)*u
 for _ in range(12):u*=u
 return u
root=Path(__file__).resolve().parents[1]
def run(i,h=.01):
 p=dict(np.load(root/'research027'/('movie%d.npz'%i)))
 x=np.linspace(-12,12,round(24/h)+1)
 D=round(1.45/h)
 idx=np.arange(-D,D+1)
 y=np.clip(np.arange(len(x))[:,None]+idx,0,len(x)-1)
 weight=np.full(len(x),h*16)
 weight[[0,-1]]*=.5
 def eval(z):
  c=np.polynomial.polynomial.polyval
  return c(x,z[:,0])[:,None]+c(x,np.r_[0,z[0,1:]])[y]+(c(x,np.r_[0,z[1:,1]])[:,None]*x[y])
 def mass(bound):
  W=np.broadcast_to(h*ex(-np.polynomial.polynomial.polyval(x,p['H'][0])+p['H'][0,0]),(2,4,len(x))).copy()
  W[1]=0
  far=abs(x)>=bound-1e-10
  W[1,:,far]=W[0,:,far];W[0,:,far]=0
  for j,take in enumerate(p['take']):
   l=p['L'][j].copy()
   l[0,0]=0
   if not take:L=eval(l)
   for reverse in range(2):
    active=j<64 if not reverse else j>=48
    u='T' if reverse and take else 'S'
    if not take:U=eval(p[u][j]) if active else 0
    for sig in [0,1]:
     k=2*reverse+sig
     if not take:Z=L+(1-2*sig)*U
     if not take:mat=ex(Z)
     w=W[:,k]
     if take:
      # map to destination x from source x+offset, recompute transposed
      z=l.copy()
      if active:z+=(1-2*sig)*p[u][j]
      T=z.T
      a=np.polynomial.polynomial.polyval
      E=a(x,T[:,0])[:,None]+a(x,np.r_[0,T[0,1:]])[y]+x[:,None]*a(x,np.r_[0,T[1,1:]])[y]
      mat=ex(E)
      win=np.lib.stride_tricks.sliding_window_view(np.pad(w,((0,0),(D,D))),len(idx),axis=1)
      new=(np.einsum('ijk,jk->ij',win,mat)+1e-100*w.sum(1)[:,None])*weight
      new[1,far]+=new[0,far];new[0,far]=0
     else:
      win=np.lib.stride_tricks.sliding_window_view(np.pad(weight,(D,D)),len(idx))
      tot=(win*mat).sum(1)+1e-100*weight.sum()
      tail=(win*mat*far[y]).sum(1)+1e-100*weight.sum()
      new=np.stack([w[0]*((win*mat*(~far[y])).sum(1)+1e-100*weight.sum()),w[1]*tot+w[0]*tail])
     W[:,k]=new+1e-180
  assert np.isfinite(W).all();return W.sum(2)
 return mass(6)
if __name__=='__main__':
 for i in range(8):print(i,run(i,.025).tolist(),flush=True)
