from pathlib import Path
import numpy as np
def show(y):
 r,a,b,c,d=y[:,-5:].T
 p=np.logaddexp(a,-a)-b
 q=np.logaddexp(c,-c)-d
 return r+np.logaddexp(p,q),np.tanh((p-q)/2)
if __name__=='__main__':
 here=Path(__file__).resolve().parent
 for i in range(8):
  x=np.load(here/f'chain{i}.npz')['data']
  w,s=show(x)
  assert np.isfinite(w).all() and x[-1,:112].all()
  print(i,len(x),*[round(float(z),8) for z in [w[1]-w[0],w[-1]-w[0],np.min(np.diff(w)),np.exp(-np.logaddexp(0,w[0]-w[1])),s[0],s[1]]])
