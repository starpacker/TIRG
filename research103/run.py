from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research100/run.py').read_text().split('C=np.zeros')[0]
pre=(here.parent/'research020/reflect.py').read_text().split('sign=np.array')[0]
pre=pre.replace('mixed,_,_=draw(rng,4)','mixed,fwd,orient=draw(rng,4)').replace('paths.append(mixed)','paths.append((fwd,orient))')
exec(src.split('exec(')[0])
exec(pre.split("for key,data")[0])
exec(('from parity_reference import W'+src.split('from parity_reference import W')[1]).replace('paths[0][0].shape','paths[0][0][0].shape'))
s=(here.parent/'research102/run.py').read_text()
s='def compress'+s.split('def compress')[1].split('for group,')[0]
s=s.replace('range(4)','range(len(start))').replace('for a,t in saved:', 'rev=[]\n  for j,(a,t) in enumerate(saved):').replace('if t[i]:X=y','if j>=48:rev.append((X if t[i] else y,np.full(len(points),t[i])))\n   if t[i]:X=y').replace('assert np.max(abs(np.array','if expected is not None:assert np.max(abs(np.array').replace('return scores','return scores,X,rev')
exec(s)
def density(a):
 u,r,l,m,v=a.T
 return logsumexp(r+np.logaddexp(l,-l)-np.log(2)-m)-logsumexp(r)
for group,((X,Z,U,film,S),orient) in enumerate(paths):
 start=X
 edges=[]
 for j in range(64):
  b,F,H=mix_front(X)
  e=std*Z[j]
  y=X+d*b+e
  c,G,J=mix_front(y)
  A=H-J+(dot(e,e)-dot(X-y-d*c,X-y-d*c))/(4*d)
  t=U[j]<np.minimum(A,0)
  edges.append((y,t))
  X=np.where(t[:,None,None,None],y,X)
 for i in range(4):
  idx=group*4+i
  first,x,rev=compress(start[i:i+1],[(y[i:i+1],t[i:i+1]) for y,t in edges],np.array(S).T[i:i+1,:2]*[.02,.0002])
  a=first[0]
  ref=np.loadtxt(here.parent/'research102'/f'film{idx}_{int(orient[i])}.txt',ndmin=2)
  assert np.allclose(a,ref,atol=1e-8,rtol=0)
  for j in range(64,N):
   b,F,H=mix_front(x)
   e=np.broadcast_to(std*Z[j,i],x.shape)
   y=x+d*b+e
   c,G,J=mix_front(y)
   A=H-J+(dot(e,e)-dot(x-y-d*c,x-y-d*c))/(4*d)
   t=U[j,i]<np.minimum(A,0)
   rev.append((np.where(t[:,None,None,None],x,y),t))
   x=np.where(t[:,None,None,None],y,x)
  second,_,_=compress(x,rev[::-1],None)
  j0=np.argmin(abs(a[:,0]-a[:,4]))
  ref=np.loadtxt(here.parent/'research102'/f'film{idx}_{1-int(orient[i])}.txt',ndmin=2)
  assert np.allclose(second[j0],ref,atol=1e-7,rtol=0)
  np.savez(here/f'film{idx}.npz',a=a,orientation=orient[i],**{f'b{j}':v for j,v in enumerate(second)})
  u=density(a)-np.array([density(v) if np.isfinite(a[j,1]) else density(a) for j,v in enumerate(second)])
  print(idx,orient[i],np.exp(a[:,1]-logsumexp(a[:,1]))@(u*np.tanh(u/2)),flush=True)
