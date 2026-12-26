"""Rank2 coefficient via exact differentiation of degree<=4 covariance polynomial.
Ordinary floating evaluations; no physical KL.
"""
from stationary_chaos_filter import *
class LinearCov(UncondTilt):
    def __init__(self,k,F,theta):
        self.B=1;self.mode=k;self.ii=np.array([k,122-k]);self.ki=int(np.where(obs==k)[0][0])
        self.F=theta*F
def derivative(k,F,h,J):
    return (poly_expect(LinearCov(k,F,-2*h),J)-8*poly_expect(LinearCov(k,F,-h),J)+8*poly_expect(LinearCov(k,F,h),J)-poly_expect(LinearCov(k,F,2*h),J))/(12*h)
def run():
    b,wh=bases();v=[];checks=[];start=time.time()
    for i,(k,F) in enumerate(b):
        d=derivative(k,F,.125,5);v.append(d)
        if i in (0,5,6,11,12,17):checks.append(float(np.max(abs(d-derivative(k,F,.2,5)))))
        print(i,k,d,time.time()-start,flush=True)
    V=np.array(v);old=json.load(open(here/'stationary_chaos_filter.json'))
    ret=dict(scope='analytic exact rank2 coefficient differentiation of Gaussian moment polynomial via degree-four exact stencil and ordinary float J5 integration, NOT physical KL',coefficients=V.tolist(),norm2=float(np.sum(V[:,-1]**2)),h_audits=checks,prev_central_diff_max=float(np.max(abs(V-np.array(old['coefficients'])))),elapsed=time.time()-start)
    print(json.dumps(ret),flush=True);(here/'rank2_exact_projection.json').write_text(json.dumps(ret,indent=2)+'\n')
if __name__=='__main__':run()
