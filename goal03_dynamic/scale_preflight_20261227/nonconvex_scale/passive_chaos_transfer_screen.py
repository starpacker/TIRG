"""Dimension-independent direct p1 polynomial moment transfer via Gaussian chaos contraction."""
from passive_path_density_bound import *
from math import factorial
from scipy.optimize import differential_evolution
def hsA(m,sH,sW,T):
    s,b,c=coeff(m,1,sH,sW,T);q=Ks+m;e=np.exp(-2*q*T)
    a=4*(b*b*(T/q**3-(1-e)/(2*q**4))+2*b*s*(1-e)/q**3+s*s*2*(1+e)/q**2)
    return np.sqrt(max(0,np.sum(counts*a))),np.sqrt(max(0,max(a)))
def chmat(d,rho,D):
    B=np.zeros((d+1,d+1))
    for n in range(d+1):
       for k in range(n//2+1):
          m=n-2*k;B[m,n]=np.sqrt(factorial(n)/factorial(m))/(factorial(k)*2**k)*rho**(m/2)*D**k
    return B
def run():
    rows=[]
    for m,T,d in [(1.5,.004,6),(1.5,.004,8),(1.5,.004,12),(1.75,.004,8),(1.5,.016,6),(1.5,.016,8),(1.5,.016,12),(1.75,.016,8)]:
        def f(z,detail=False):
            h,w=z;H,A=hsA(m,h,w,T)
            if A>=.999:return 1e5
            rho=1/(1-A);D=rho*H;lf=eval_bound(m,1,h,w,T);B=chmat(d,rho,D);norm=np.linalg.svd(B,compute_uv=False)[0]
            score=np.exp(lf/2)*norm
            return (score,H,A,rho,D,np.exp(lf),norm)if detail else np.log(score)
        opt=differential_evolution(f,[(0,15),(0,20)],seed=2270660,popsize=8,maxiter=60,tol=1e-8);h,w=np.round(opt.x,3);score,H,A,rho,D,z,n=f([h,w],True)
        row=dict(m=m,T=T,degree=d,sH=float(h),sW=float(w),factor=float(z),tilt_HS=float(H),max_mode_HS=float(A),rho=float(rho),cov_shift_HS=float(D),chaos_transform_norm=float(n),combined_L2_factor=float(score));rows.append(row);print(row,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='dimension-independent p1 polynomial moment transfer, numerical parameter optimization not certified yet',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
