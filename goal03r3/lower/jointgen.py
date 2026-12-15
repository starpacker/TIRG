"""Independent auxiliary integration for the final-shell and odd joint system."""
from pathlib import Path
import odd as o
import numpy as np
abc=[(i,j,122-l) for i in np.flatnonzero(o.k==9) for j in np.flatnonzero(o.k==18) for l in np.flatnonzero(o.k==45) if np.array_equal(o.u[i]+o.u[j],o.u[l])]
abc=np.array(abc)
assert abc.shape==(24,3)
def run():
 rng=np.random.default_rng(91020163231)
 out=[]
 for j in range(256):
  X=o.gaussian(rng,32)
  a=o.evaluate(X)
  T=X[:,abc].prod(axis=2).real.mean(axis=1)
  out.append(np.column_stack([a,X[:,61].real/.60,T/.0018]))
  if (j+1)%64==0:print((j+1)*32,flush=True)
 d=np.concatenate(out)
 assert d.shape==(8192,10)
 path=Path(__file__).with_name("joint.npz")
 if path.exists():np.testing.assert_allclose(d,np.load(path)['base'],rtol=1.e-10,atol=1.e-9)
 else:np.savez_compressed(path,base=d)
if __name__=='__main__':run()
