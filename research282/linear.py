from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research281'))
from full import *
src=(root/'research281/full.py').read_text()
src=src[src.index('def solve'):src.index('if __name__')]
src=src.replace(' lam,B=',""" A=(mat*(3*s*(inv(Y).reshape(len(X),-1)**2+.246))[:,None,:])@mat.T/ngrid
 P1=A@A
 assert np.max(abs(P1.trace(axis1=1,axis2=2)-m2[0]))<1e-9
 M+=P1*(h/144)
 mu+=m2[0]*(h/144)
 b1=(m2[0]**2+2*(P1*P1).sum(axis=(1,2)))**.25
 b2=np.sqrt(m2[1])*15**.25
 b3=np.sqrt(m2[2])*93**.25
 # parity orthogonality
 rem=h/144*np.sqrt((2*b1*b3+b2**2+b3**2)**2+(2*b2*(b1+b3))**2)
 lam,B=""").replace('out.append([','out.append([rem[j],')
exec(src)
if __name__=='__main__':
 data=np.vstack([solve(x,192) for x in np.split(X,32)])
 np.save(root/'research282/result.npy',data)
 print('check',abs(data[:8]-solve(X[:8],384)).max(0))
 v=np.load(root/'research280/v.npy')
 O,we,*_=np.load(root/'research279/46.npy')
 y=data[:,[6,8]].mean(1)-data[:,4]-v[1:3].sum(0)/2
 cost=we*(np.linalg.norm(v[7:9],axis=0)/2+data[:,0])
 for a in [data[:,0],y,cost,y-cost]:
  print(a.mean(),np.quantile(a,[.1,.5,.9]))
 print(np.sum(y>cost),np.sum(y< -cost))
