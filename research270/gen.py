from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research269'))
s=(Path(__file__).resolve().parents[1]/'research269/pair.py').read_text()
exec(s[:s.index('A,Ap,B,Bp,D=')].replace('from estimate import *',"sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research268'))\nfrom estimate import *").replace('import estimate','').replace('estimate.out','out'))
store=Path(__file__).parent
# u,up and v for omitted rows
weights7=[u,up,six(2),six(3)]
low=np.r_[v5[1],n]
del data,Y
def positive():
 R,D,E=[abs(sparse.load_npz(here/('tmp'+k+'.npz'))) for k in 'RDE']
 G=abs(A+.02*B)
 def act(v):
  a,b=v[:len(idx)],v[len(idx):]
  return np.r_[G.T@a+R.T@b,abs(T)@a+E.T@(D.T@b)+rate*b]
 return act
def norm(x):return np.sqrt(low@(x*x))
def gen():
 ad=model()[1]
 pos=positive()
 v=np.zeros(len(low));target=idx[orb((H[1,2,0],H[-1,-2,0]))]
 v[target]=1
 ab=np.zeros_like(v);b=np.zeros_like(v)
 degree=20
 gram=[];cost=[]
 for j in range(16):
  if j==4:v[target]-=1
  Z=[v]
  for k in range(degree):Z.append(ad(Z[-1])*(.004/(k+1)))
  Z=np.array(Z)
  assert np.isfinite(Z).all()
  w=.004/np.arange(1,degree+2)
  b+=w@Z
  mass=w@abs(Z)
  ab+=mass
  tail=.004*norm(ad(Z[-1]))/(degree+1)
  cost.append([tail,norm(pos(mass)),mass.sum(),norm(abs(Z).sum(0))])
  gram.append([(Z*f)@Z.T for f in weights7])
  v=Z.sum(0)
  print(j,cost[-1],flush=True)
 sel=(p%2==0)
 a=np.where(sel,z,b)
 d=ad(a)*sel
 print('static',d[0],norm(d*(p!=0)),norm(pos(abs(a))),abs(a).sum(),norm(pos(ab)),ab.sum(),np.sqrt(weights7[3]@z**2))
 np.savez(store/'trial.npz',cost=cost,gram=gram,static=np.array([d[0],norm(d*(p!=0)),norm(pos(abs(a))),abs(a).sum(),norm(pos(ab)),ab.sum(),np.sqrt(weights7[3]@z**2)]))
if __name__=='__main__':gen()

