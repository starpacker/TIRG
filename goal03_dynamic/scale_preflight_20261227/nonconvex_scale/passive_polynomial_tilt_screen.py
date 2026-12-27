"""p=1 Gaussian quadratic path envelope transfers polynomial moments directly.
No Hölder/hypercontractive p=2 cost; auxiliary covariance only."""
from passive_path_density_bound import *
from scipy.optimize import differential_evolution
def covariance(q,b,s,T,ts):
    w2=q*q-4*b
    # complex intermediates allowed for w imaginary; analytic limit w=0
    w=np.sqrt(complex(w2))
    r=q-4*s
    def u(t):
        return np.cosh(w*t)+r*(np.sinh(w*t)/w if abs(w)>1e-14 else t)
    def du(t):return w*np.sinh(w*t)+r*np.cosh(w*t)
    W=du(T)+r*u(T)
    A=np.array([[2*u(min(x,y))*u(T-max(x,y))/W for y in ts]for x in ts])
    assert np.max(abs(A.imag))<1e-9
    return A.real
def run():
   rows=[]
   for m,T in [(1.5,.004),(1.75,.004),(2.974,.004),(1.5,.016),(1.75,.016),(2.974,.016)]:
      opt=differential_evolution(lambda z:eval_bound(m,1,*z,T),[(0,25),(0,60)],seed=7,popsize=8,maxiter=55,tol=1e-8)
      sH,sW=np.round(opt.x,3);cost=np.exp(eval_bound(m,1,sH,sW,T));s,b,const=coeff(m,1,sH,sW,T);ts=np.linspace(0,T,5)
      detail=[]
      for qi,bi,n in zip(Ks+m,b,counts):
         C=covariance(qi,bi,s,T,ts);G=np.exp(-qi*abs(ts[:,None]-ts[None,:]))/qi
         L=np.linalg.cholesky(G);C1=np.linalg.solve(L,np.linalg.solve(L,C).T).T;ev=np.linalg.eigvalsh((C1+C1.T)/2)
         detail.append(dict(K=float(qi-m),n=int(n),ratio_min=float(ev[0]),ratio_max=float(ev[-1]),variance_max_ratio=float(np.max(np.diag(C)/np.diag(G)))))
      row=dict(m=m,T=T,sH=float(sH),sW=float(sW),factor=float(cost),max_ratio=max(x['ratio_max']for x in detail),min_ratio=min(x['ratio_min']for x in detail),modes=detail);rows.append(row);print({k:v for k,v in row.items()if k!='modes'},flush=True)
   Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='p1 direct Gaussian polynomial moment transfer numerical parameter search pending outward covariance audit',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
