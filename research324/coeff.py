from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research322/reverse.py').read_text().split("def replay")[0])
ns={}
s=(root/'research024/transfer.py').read_text()
exec('import numpy as np\n'+s[s.index('from parity_reference'):s.index('def collect')],ns)
def conv(x,y):
 C,Z,S,k,L,H=ns['edge'](x,y)
 n=len(x)
 a=np.zeros((n,7,7));b=a.copy();c=a.copy()
 a[:,:,0]=-C/.004;a[:,0,2]=-1/.004;a[:,:4,1]=-2*Z/.004
 b[:,:4,0]=S;b[:,0,1]=k;c[:,:5,0]=H
 return a,b,L,c
def extract(dat,i,index):
 X,W,V,E=dat
 st=np.array(X)[:,i]
 eta=np.array([e[i] for e,r in E])
 mv=np.any(st[1:]!=st[:-1],axis=(1,2,3))
 sk=st[np.r_[True,mv]]
 old=st[:-1].copy()
 x=np.where(obs,st,sk[::-1][np.cumsum(np.r_[0,mv])])
 old[:,0,0,0]=0;x[:,0,0,0]=0
 y=st[:-1]+d*mix_front(st[:-1])[0]+eta
 y[:,0,0,0]=0
 e=y-old-d*mix_front(old)[0];e[:,0,0,0]=0
 for j,seq in enumerate([np.vstack([old,st[-1:]]),x]):
  seq[:,0,0,0]=0
  a0=seq[:-1]
  m=a0+d*mix_front(a0)[0]
  u=Q**2*old;v=Q**2*a0
  norm=lambda t:t/np.sqrt(dot(t,t))[:,None,None,None]
  h=norm(u)-norm(v)
  c=np.divide(2*dot(h,e),dot(h,h),out=np.zeros(N),where=dot(h,h)>1e-20)
  r=e-h*c[:,None,None,None]
  dest=np.where(mv[:,None,None,None],seq[1:],m+r)
  dest[:,0,0,0]=0
  l,p,cost,H=conv(a0,dest)
  t,q,back,J=conv(dest,a0)
  tr=lambda z:z.transpose(0,2,1)
  out=dict(L=l,A=H-tr(J)+tr(t)-l,S=p,T=tr(q),V=np.stack([cost,back],1),H=H[:,:,0],take=mv)
  if j==0:
   ref=np.load(root/f'research027/movie{index}.npz')
   for k in out:assert np.allclose(out[k],ref[k],rtol=0,atol=2e-9),(k,np.max(abs(out[k]-ref[k])))
  np.savez_compressed(root/f'research324/movie{index*2+j}.npz',**out)
for k,path in enumerate(paths):
 dat=collect(path)
 for i in range(4):extract(dat,i,4*k+i)
