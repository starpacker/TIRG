from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research243/replay.py').read_text().split('for k,(X')[0]
s=s.replace('a[:,0,0,0]+=c','a[:,0,0,0]+=c*alpha').replace('w[:,0,0,0]+=c','w[:,0,0,0]+=c*beta')
exec(s)
centers=[]
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  idx=k*4+i
  x=states[:,i]
  t=flags[:,i]
  b,F,H=mix_front(x)
  pr=x[:-1]+d*b[:-1]+prop[:,i]
  f=F[:-1,0,0,0].real*(np.arange(112)<64)
  q=np.where(t,-F[1:,0,0,0].real,F[:-1,0,0,0].real)*(np.arange(112)>=48)
  B=g*g*d*np.array([dot(F[:64],F[:64]).sum(),dot(F[49:],F[49:]).sum()])/4
  for j,v in enumerate([f-q,f+q]):
   v=v/np.linalg.norm(v)
   alpha=np.r_[0,np.cumsum(t*v)]
   beta=alpha[:-1]+v
   center=v@(pr-x[:-1])[:,0,0,0].real
   centers.append(center)
   print(idx,j,center,flush=True)
   nodes=4*np.cos(np.pi*(np.arange(7)+.5)/7)
   vals=np.stack([values(x,pr,t,c) for c in nodes])
   co=np.polynomial.chebyshev.chebfit(nodes/4,vals,6)
   for c in (0.,-.221,.413):
    assert np.max(abs(np.polynomial.chebyshev.chebval(c/4,co)-values(x,pr,t,c)))<1e-7
   np.savez(here/f'fiber{2*idx+j}.npz',co=co,t=t,B=B,v=v)
np.savetxt(here/'centers.txt',centers)
