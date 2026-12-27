"""Exact Gaussian b_c norm and diagnostic drift-score contribution; no physical trajectory."""
from physical_quartic_batch_tangent import *
from fractions import Fraction as F
def run():
 m=F(3,2);v=[1/(F(int(k))+m)for k in K];cc=F(206,5);mean=sum((F(int(k))-cc/2)*vv for k,vv in zip(K,v))-cc
 var=F(0);hist=[F(0)]*N
 for i,a in enumerate(M.keys):
    for j,b in enumerate(M.keys):
       k=M.idx.get(tuple(a+b),None)
       if k is None:continue
       c=(F(int(K[i]+K[j]-K[k]))-cc)/2
       x=2*c*c*v[i]*v[j];var+=x;hist[i]+=x
 rng=np.random.default_rng(202612270798);n=512;vals=[]
 for start in range(0,n,32):
    X=realnoise(rng,min(32,n-start),N)/np.sqrt(K+float(m));F0,KF=M.field(np.stack([X,K*X]));B=bc(X,F0,KF)
    D0=(float(m)-1)*X-M.modes(F0**3)/6
    vals.append(np.column_stack([dot(B,B),dot(B,D0)]))
 a=np.concatenate(vals);out=dict(scope='exact reference Gaussian active vector norm; score drift polynomial population RMS only diagnostic',seed=202612270798,n=n,mean_uniform=str(mean),b_squared_exact=str(var+mean*mean),b_squared_display=float(var+mean*mean),b_variance=float(var),input_mode_hist_max_fraction=float(max(hist)/var),martingale_score_RMS_T016_upper=float(np.sqrt(.008*float(var+mean*mean))),b_squared_sample=float(a[:,0].mean()),drift_score_polynomial_RMS_sample=float(np.sqrt(np.mean(a[:,1]**2))),drift_score_RMS_T016_minkowski_diagnostic=float(.008*np.sqrt(np.mean(a[:,1]**2))))
 (here/'canonical_active_score_reference_screen.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
