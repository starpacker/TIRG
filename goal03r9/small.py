from tower import *
S,n,t,M,ps=form(4,16)
f=np.eye(1,len(t))[0]
for u in (1.545,1.53,1.52):
 a,z=eigsh(S+sparse.diags(u*n),k=1,which='LA',tol=1e-10,v0=f)
 f=z[:,0];f*=np.sign(f[0])
 for cut in (1250,1800,2500,3500,4500,6000,7500,9500):
  l=f.copy()
  l[np.argsort(-abs(l)*np.sqrt(1+t))[cut:]]=0
  l/=np.linalg.norm(l)
  inds=np.flatnonzero(l)
  print('u, cut, high, number, L',u,cut,len(set(inds%len(ps))),n@l**2,l@(S@l),flush=True)
  if l@(S@l)>.005 and n@l**2>3.2:
   np.savez_compressed(here9/'witness.npz',pts=[ps[j%len(ps)]+(-1,)*(4-len(ps[j%len(ps)])) for j in inds],power=inds//len(ps),coef=(l/M)[inds])
   break


j=np.flatnonzero(n>0)
a,z=eigsh(S[j][:,j],k=1,which='LA',tol=1e-10,v0=np.cos(j))
v=np.r_[0.,z[:,0]]
v*=np.sign(v[1])
for cut in [10,20,30,40,60,100,200,400,800]:
 h=v.copy();h[np.argsort(-abs(h)*np.sqrt(t+1))[cut:]]=0
 h/=np.linalg.norm(h)
 val=h@(S@h)
 print('massless',cut,val,flush=True)
 if val>.05:
  ii=np.flatnonzero(h)
  np.savez_compressed(here9/'massless.npz',pts=[ps[j%len(ps)]+(-1,)*(4-len(ps[j%len(ps)])) for j in ii],power=ii//len(ps),coef=(h/M)[ii])
  break
