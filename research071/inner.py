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
 x=np.linspace(-6,6,round(12/h)+1)
 D=round(0.8/h)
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
   from math import comb
   a=p['A'][j]
   b=np.zeros_like(a)
   for m,n in zip(*a.nonzero()):
    for r in range(n+1):b[m+n-r,r]+=a[m,n]*comb(n,r)
   v=idx[None,:]*h*(1-2*int(take))
   X=x[y] if take else x[:,None]
   c=np.polynomial.polynomial.polyval
   A=0
   for r in range(6,-1,-1):
    row=c(x,b[:,r])
    A=A*v+(row[y] if take else row[:,None])
   B=abs(b)
   dx=np.arange(1,7)[:,None]*B[1:]
   dv=np.arange(1,7)*B[:,1:]
   # axis bounds on adjoining cells
   radius=np.arange(13)*.5+.011
   tab=1e-8+h*(c(abs(v[0])+2*h,c(radius,dx))+2*c(abs(v[0])+2*h,c(radius,dv)))
   variation=tab[np.ceil(abs(X)*2).astype(int),np.arange(len(idx))]
   if take:accept=np.minimum(0,A+variation)
   else:reject=np.maximum(0,1-ex(np.minimum(0,A-variation)))+1e-8
   for reverse in range(2):
    active=j<64 if not reverse else j>=48
    u='T' if reverse and take else 'S'
    if not take:U=eval(p[u][j]) if active else 0
    for sig in [0,1]:
     k=2*reverse+sig
     action=p["V"][j,int(reverse and take)] if active else 0
     if not take:Z=L-action+(1-2*sig)*U
     if not take:mat=ex(Z)*reject
     w=W[:,k]
     if take:
      # map to destination x from source x+offset, recompute transposed
      z=l.copy()
      if active:z+=(1-2*sig)*p[u][j]
      T=z.T
      a=np.polynomial.polynomial.polyval
      E=a(x,T[:,0])[:,None]+a(x,np.r_[0,T[0,1:]])[y]+x[:,None]*a(x,np.r_[0,T[1,1:]])[y]
      mat=ex(E+accept-action)
      win=np.lib.stride_tricks.sliding_window_view(np.pad(w,((0,0),(D,D))),len(idx),axis=1)
      new=(np.einsum('ijk,jk->ij',win,mat)+1e-48*w.sum(1)[:,None])*weight
      new[1,far]+=new[0,far];new[0,far]=0
     else:
      win=np.lib.stride_tricks.sliding_window_view(np.pad(weight,(D,D)),len(idx))
      tot=(win*mat).sum(1)+1e-48*weight.sum()
      tail=(win*mat*far[y]).sum(1)+1e-48*weight.sum()
      new=np.stack([w[0]*((win*mat*(~far[y])).sum(1)+1e-48*weight.sum()),w[1]*tot+w[0]*tail])
     W[:,k]=new+1e-180
  assert np.isfinite(W).all();return W.sum(2)
 return mass(3)
if __name__=='__main__':
 import sys
 for i in map(int,sys.argv[1:]):print(i,run(i,.01).tolist(),flush=True)

