from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
exec((root/'research331/control.py').read_text().split('results=[]')[0])
from scipy.special import softmax
code=(root/'research320/orbit.py').read_text()
exec(code[code.index('I=np.indices'):code.index('for j in range(3)')].replace('range(32)','range(16)'))
data=np.load(root/'research320/weights.npz')['data']
def sample(i):
 z0,k,j,mv,_=chain(collect(paths[i//4]),i%4)
 out=[]
 for n0,mask0 in enumerate(phase):
  z1=z0*mask0
  d0=z1,k,j,mv,0
  y=(compute(d0,0)-compute(d0,1))/2
  _,_,L,M,T,B=data[i,n0]
  assert np.max(abs(y[...,0]-.5*(np.exp(-M)*np.cosh(L)-np.exp(-B)*np.cosh(T))))<1e-10
  out.append(y)
  print(i,n0,flush=True)
 np.save(root/f'research333/control{i}.npy',out)
sample(int(sys.argv[1]))
