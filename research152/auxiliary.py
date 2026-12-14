from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research149/match.py').read_text().split('def run(i)')[0])
anchor=np.load(here.parent/'out/steady/anchor.npz')
obs=anchor['y']
aux=(obs-anchor['films'])/np.sqrt(anchor['var'])
tau=np.arange(0,20,4)
for j,q in enumerate([10,19,46]):
 r=1-.001*q
 C=.002/(1-r*r)*r**abs(tau[:,None]-tau)+anchor['var'][j]*np.eye(5)
 aux[:,:,j]=aux[:,:,j]@np.linalg.cholesky(C).T
def embed(u):
 t=np.zeros((5,)+mask.shape,complex)
 t[(slice(None),*ix)]=u
 t[(slice(None),*tuple(-j for j in ix))]=u.conj()
 return t[:,mask]
assert np.max(abs(np.stack([embed(u) for u in obs])-Y))<1e-9
np.save(here/'reference.npy',aux)
for i in range(8):
 a,e,y=load(i)
 out=[]
 for j,u in enumerate(aux):
  for t in [embed(u),embed(u)[::-1]]:
   x,w=replace(a,e,y,t)
   out.append(score(x,w,t))
   rows.clear()
 np.savetxt(here/f'aux{i}.txt',out)
 print(i,flush=True)
