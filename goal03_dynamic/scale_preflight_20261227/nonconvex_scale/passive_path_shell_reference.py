"""Optimize shellwise stationary OU reference for valid passive path density upper.
Reference only, not any physical parameter change."""
from passive_path_density_bound import *
from scipy.optimize import minimize
def fun(x,p=2.):
 d=np.array(x[:-2]);sH,sW=x[-2:];q=Ks+1+d
 V=np.sum(counts/q);logZ=np.sum(counts*d/q)/2-V*V/8
 s=p*(d/2-sH/12)/2;b=p*(N/4+d*(2*(Ks+1)+d)/4-sW/6-sW*sW/48)
 const=p*(sH*sH/24+T*(-np.dot(counts,d)/2+sW*sW/12+sW**3/72))
 z=0.
 for qi,si,bi,n in zip(q,s,b,counts):
    vec=expm(T*np.array([[0.,-4.],[bi,-2*qi]]))@np.array([1.,si]);xx,yy=vec;den=xx*(1-2*si/qi)-2*yy/qi
    if xx<=0 or den<=0:return 1e5
    z-=.5*n*np.log(den)
 return -logZ+(const+z)/p
def run():
 rows=[]
 for p in [1.25,1.5,2.,3.,4.]:
    opt=minimize(lambda x:fun(x,p),np.r_[np.ones(len(Ks))*.5,5.5,5.5],method='L-BFGS-B',bounds=[(-.75,8.)]*len(Ks)+[(0,30),(0,60)],options={'maxiter':2000,'ftol':1e-12})
    x=np.round(opt.x,4);v=fun(x,p);r=dict(p=p,Ks=Ks.tolist(),delta=x[:-2].tolist(),sH=float(x[-2]),sW=float(x[-1]),log_Lp=v,Lp=float(np.exp(v)),optimizer_success=bool(opt.success))
    rows.append(r);print(r,flush=True)
 out=dict(scope='floating analytic path density bound optimization, reference only',rows=rows)
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
