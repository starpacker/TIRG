from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research338/opt.py').read_text().split('if __name__')[0])
# interpolate efficient one dimensional threshold cost
from scipy.interpolate import PchipInterpolator
from scipy.optimize import differential_evolution
ys=np.arange(1.,11.,.001)
def opt(a,initial):
 res=minimize(lambda z:np.log(terms(a,*z)[0]),initial,method='Nelder-Mead',bounds=[(.256,.51),(.03,.4)],options={'maxiter':45})
 b,h=res.x
 b=y0[np.abs(l-b).argmin()]*.00064
 cost,J,D=terms(a,b,h)
 return cost,b,h,J,D
xs=np.arange(1.40,4.91,.05)
# coarser GL for search
x,w=roots_legendre(32)
results=[]
init=[.256,.09]
for a in xs:
 r=opt(a,init)
 results.append(r)
 init=r[1:3]
np.save(root/'research339/grid.npy',results)
P=PchipInterpolator(xs,[t[0] for t in results])
def solve(t,delta,show=False):
 a,d,u=t
 def val(k):
  m=np.maximum(ys-k,0)
  return m+np.expm1(-m)
 c=((ys*(1-np.exp(-ys))-u*val(a)-(1-u)*val(d))/(1-np.exp(-ys/2))**2).max()
 if show:print(t,c,opt(a,[.28,.09]),opt(d,[.42,.17]),flush=True)
 return c*delta+u*P(a)+(1-u)*P(d)
for v in [.00185556,.00055590]:
 res=differential_evolution(solve,[(1.42,2.5),(2.6,4.8),(.3,.9)],args=(v,),tol=1e-9,seed=339)
 print(res.fun)
 solve(res.x,v,True)
