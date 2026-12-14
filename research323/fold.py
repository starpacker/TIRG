from pathlib import Path
from scipy.special import ndtr,ndtri
root=Path(__file__).resolve().parents[1]
src=(root/'research322/reverse.py').read_text()
src=src[:src.index(' if mode==0:')]+"""
 if level:
  j=np.where(~move)[0]
  n=Q**2*x[j]
  n=n/np.sqrt(dot(n,n))[:,None,None,None]
  t=dot(n,e[j])/np.sqrt(2*d)
  vals=ndtri((ndtr(t)[:,None]+np.arange(level)/level)%1)
  u=(e[j,None]+(np.sqrt(2*d)*(vals-t[:,None]))[:,:,None,None,None]*n[:,None]).reshape(-1,*x.shape[1:])
  repeat=lambda a:np.repeat(a[j],level,axis=0)
  y=repeat(x)+d*repeat(f)+u
  fm,G,J=mix_front(y)
  r=repeat(x)-y-d*fm
  loss=-np.expm1(np.minimum(0,repeat(H)-J+(dot(u,u)-dot(r,r))/(4*d))).reshape(len(j),level)
  if not np.all(loss.sum(1)>0):return -np.inf,0.,0.
  L=-H[0]+(flag[move]-dot(v,v)[move]/(4*d)).sum()-dot(e[j],e[j]).sum()/(4*d)+np.log(loss.mean(1)).sum()
  z=.01*dot(u,repeat(F)).reshape(len(j),level)
  def val(bwd):
   sel=move&(np.arange(N)>=48 if bwd else np.arange(N)<64)
   s=.01*(dot(back0,G0) if bwd else dot(v,F))[sel].sum()
   t=-1e-7*(dot(G0,G0) if bwd else dot(F,F))[sel].sum()
   k=j>=48 if bwd else j<64
   w=np.exp(z[:,:,None]*sign-1e-7*dot(F[j],F[j])[:,None,None])
   ratios=(w*loss[:,:,None]).sum(1)/loss.sum(1)[:,None]
   return np.mean(np.exp(t+s*sign)*ratios[k].prod(0))
  p,q=val(False),val(True)
 return L,p,q
"""+src[src.index('rows=[]'):]
src=src.replace(' if level:', ' back0,G0=r,G\n if level:').replace('for j in range(3)]','for j in [0,2]]').replace('for j in range(3):\n L','for j in range(2):\n L').replace("root/'research322/data.npy'","root/f'research323/data{level}.npy'")
body=src[src.index("rows=[]"):]
exec(src[:src.index('rows=[]')])
sets=[collect(p) for p in paths]
for level in [4,16,64]:
 print('level',level,flush=True)
 exec(body.replace('for p in paths:\n dat=collect(p)','for dat in sets:'))
