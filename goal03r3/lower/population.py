"""Fixed auxiliary static sample for the discrete odd-response bounds."""
from pathlib import Path
from odd import sample,np
def run():
 a=sample(86530273419,24576,None)
 assert a.shape==(24576,3,8)
 assert np.isfinite(a).all()
 path=Path(__file__).with_name('static.npz')
 if path.exists():
  np.testing.assert_allclose(np.load(path)['base'],a,rtol=1e-10,atol=1e-9)
 else:
  np.savez_compressed(path,base=a)
if __name__=='__main__':run()
