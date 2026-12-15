from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'goal03r5'))
from filtering import *
F=kron([basis(x) for x in 2.670105867352688+np.array([9,45,18,18])])
def rows():
 for row in [(0,2,1,1),(1,0,1,1)]:
  i=np.ravel_multi_index(row,(5,)*4)
  yield str(row),(F[i]-F[624-i])/2
 for n in (1,2):
  v=np.zeros([5]*4)
  rho=sum(np.exp(-.004*n*(2*2.670105867352688+np.array([54,36]))))
  for i,j,c in ((0,n*2,1),(0,n,-rho/2),(n,2*n,-rho/2)):
   v[j,j,i,i]+=c;v[i,i,j,j]-=c
  yield f'W{n}',v.ravel()
 for label in ['switch','contact','contrast']:
  for k,w in enumerate(np.load(root/f'goal03r5/{label}.npz')['dual']):
   yield f'{label}{k}',w
def report(t):
 d=np.load(base/f'joint{t}.npy')
 print('extra',t,'first derivative defect',abs(d[:,2]-np.load(root/'goal03r5/slope5.npy')).max())
 a=d[:,0];b=d[:,1]
 for label,w in rows():
  print(label,'before',w@a,'after',w@(a+b),'paired',w@((a+b)[:,1:]-(a+b)[:,[0]]))
if __name__=='__main__':
 for n in sys.argv[1:]:report(int(n))
