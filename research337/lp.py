from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research286'))
from mix import *
from scipy.optimize import linprog,minimize
def vals(a):
 def obj(z):
  return np.log(terms(a,z[0],z[1])[0])
 best=min([minimize(obj,[b,.12],method='Nelder-Mead',bounds=[(.29,.48),(.015,.50)],tol=2e-6) for b in [.29,.36,.44]],key=lambda r:r.fun)
 b,h=best.x
 b=round(b,3)
 cost,J,_=terms(a,b,h)
 return cost,b,h,J
da=np.arange(1.5,6.51,.05)
ys=np.arange(1.4,10,.005)
F=np.array([vals(a) for a in da])
np.save(Path(__file__).with_name('values.npy'),F)
for d0 in [.00185556,.00055590]:
 m=np.maximum(ys[:,None]-da,0)
 mat=np.column_stack([m+np.expm1(-m),(1-np.exp(-ys/2))**2])
 lp=linprog(np.r_[F[:,0],d0]*1e6,-mat*1e3,-ys*(1-np.exp(-ys))*1e3,np.r_[np.ones(len(da)),0][None,:],[1])
 assert lp.success
 print(d0,lp.fun/1e6,lp.x[-1])
 for j in np.where(lp.x[:-1]>1e-8)[0]:print(round(da[j],4),lp.x[j],*F[j])
 np.save(Path(__file__).with_name('lp%d.npy'%round(d0*1e6)),lp.x)
