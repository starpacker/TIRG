import numpy as np
import os
from scipy.sparse import csc_matrix,diags
from scipy.sparse.linalg import gmres
typ='u8,i4,i4,f8'
lo=np.fromfile('lo',typ);hi=np.fromfile('hi',typ)
wl=lo['f3']**.5;lam=lo['f2']/500
ww=hi['f3']**.5;hlam=hi['f2']/500
n=len(lo);m=len(hi)
L=np.fromfile('L',dtype='i4,i4,i8,i4,i4')
l=csc_matrix((L['f2'].astype(float)/3e14,(L['f0'],L['f1']%(n+5))),shape=(n,n+5))
D=np.array([(int(z).bit_length()+6)//7 for z in lo['f0']]);print('ranks',np.bincount(D))
eo=(-1.)**D
A=(l[:,:n]+diags(eo)@l[:,:n]@diags(eo))*.5;A.eliminate_zeros()
B=l[:,:n]-A;B.eliminate_zeros()
t=lam[1:]**-.5
R=diags(t*wl[1:]);E=diags(t/wl[1:]);M=-R@A[1:,1:]@E
def solve(p):
 u,info=gmres(M,R@p[1:],rtol=1e-13);assert not info
 return np.r_[0,E@u]
def load(f):
 x=np.fromfile(f,'u8,f8,f8');g=(x['f1']+x['f2'])/2
 out=[]
 for y in [lo,hi]:
  t=y['f0'].argsort()
  pos=t[np.minimum(y['f0'][t].searchsorted(x['f0']),len(t)-1)]
  a=y['f0'][pos]==x['f0']
  v=np.zeros(len(t));v[pos[a]]=g[a]
  out.append(v)
 assert sum(np.count_nonzero(o) for o in out)==np.count_nonzero(g)
 return out
def tests():
 rhs,_=load('rhs')
 a,h=load('joint')
 direct,high=load('direct') if os.path.exists('direct') else (np.zeros(n),np.zeros(m))
 s=solve(rhs);u=solve(a);v=solve(B@u+direct)
 print('anchor gamma B_u',(B@u)[0],'post',(B@u+A@v)[0])
 for w in [s,u,v]:print('norms',np.linalg.norm(w*wl),np.linalg.norm(w*wl*lam**.5),np.max(abs(w)))
 print('score-anchor orthog',s@(wl*wl*a))
 np.savez("trial",s=s,u=u,v=v)
 H=np.memmap('H',dtype='i4,i4,i4',mode='r');d=np.empty((m,3));x=np.stack((s,u,v),axis=1);d[:]=0
 for j in range(0,len(H),1000000):
  y=H[j:j+1000000]
  mat=csc_matrix((y['f2'].astype(float)/1500,(y['f0'],y['f1']%(n+5))),shape=(m,n+5))
  d+=mat[:,:n]@x
 sel=hi['f0']>=2**42
 r=np.array([sel*d[:,0],sel*d[:,1]+h,(~sel)*(d[:,1]+d[:,2])+high]).T
 for i in range(3):
  y=r[:,i]*ww
  print("fee",i,np.linalg.norm(y),np.linalg.norm(y/hlam**.5),np.linalg.norm(y/hlam))
 print('res cross',np.sum(ww**2*r[:,0]*r[:,1]/hlam))
 hi['f0'][np.r_[np.argsort(-abs(r[:,1])*ww)[:3500],np.argsort(-abs(r[:,2])*ww)[:2000]]].tofile('extra')
if __name__=="__main__":tests()
