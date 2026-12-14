import sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research265'))
from edge import *
from scipy.optimize import minimize
import inspect
src=inspect.getsource(dual).replace('dual(N,M=16)','project(N,j,M=10)').replace('1,0,0','1,j,0').replace('-1,j,0','-1,-j,0').replace('idx,Y,h,z','idx,Y,h,z,r[0]+(A.T@z)[0],a*(d==5)')
exec(src)
def go():
 items=[project(5,j) for j in range(3)]
 idx,_,h,_,_,a=items[0]
 x,n,r,T=edge(idx)
 d=np.array(list(map(len,idx)))
 u=np.array([v[1] for v in items])
 z=np.array([v[3] for v in items])
 signal=np.array([v[4] for v in items])
 S=T@(z*(d==4)+(h@u)*(d==5)).T
 stat=S.T@(S*n[:,None])
 D=[];E=[]
 for t in range(len(h)):
  Q=u[:,t,:].T
  R=T@Q
  D.append(R.T@(R*n[:,None]))
  E.append(Q.T@(Q*a[:,None]))
 np.savez(Path(__file__).with_name('gram.npz'),D=D,E=E,h=h,s=signal,stat=stat)
if __name__=='__main__':go()
