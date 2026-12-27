"""Optional static-only local Jacobian developer at a frozen center; finite-burn numerical.
No arrow and no validation or R6. One stochastic primal path with two implicit tangents."""
from field_static_tangent import *
def run(R,r,H,seed,n=8,h=.004,burn=4.,sample=8.):
 C=FieldTangent(R,r,H,h);rng=np.random.default_rng(seed);st=time.time();X=C.initial(rng,n);V=np.zeros((2,*X.shape),complex)
 out=[];B=round(burn/h);T=B+round(sample/h);stride=max(1,round(.016/h));i=C.model.i0;s=C.model.K==9
 for j in range(T):
    X,V=C.step_tan(X,V,realnoise(rng,n,C.N),tol=max(h**4,1e-12))
    if j>=B and (j-B)%stride==0:
       z=X[:,i].real;v=V[:,:,i].real;S1=np.mean(abs(X[:,s])**2,axis=1);dS1=2*np.mean((V[:,:,s]*X[None,:,s].conj()).real,axis=-1)
       out.append(np.column_stack([z,z*z,S1,v.T,(2*z*v).T,dS1.T]))
    if j%500==499:print('static tangent',R,j+1,T,time.time()-st,flush=True)
 A=np.array(out)
 def stat(a):
    mu,z2,S1,*d=a.mean((0,1));S0=z2-mu*mu;d=np.array(d).reshape(3,2);d0=d[1]-2*mu*d[0];ratio=S0/S1
    m=mu/np.sqrt(S0);xi=np.sqrt(max(0,ratio-1))/(2*np.pi)
    J=np.stack([d[0]/np.sqrt(S0)-mu*d0/(2*S0**1.5),(d0/S1-S0*d[2]/S1**2)/(4*np.pi*np.sqrt(max(1e-15,ratio-1)))])
    return np.r_[m,xi,J.ravel()]
 z=stat(A);jk=np.array([stat(np.delete(A,j,axis=1))for j in range(n)]);se=np.sqrt((n-1)/n*np.sum((jk-jk.mean(0))**2,axis=0))
 d=dict(scope='finite-burn static parameter tangent developer Jacobian; not stationary derivative or acceptance',R=R,r=r,H=H,seed=seed,n=n,h=h,burn=burn,sample=sample,mean_norm=float(z[0]),xi_over_L=float(z[1]),J=z[2:].reshape(2,2).tolist(),jackknife_SE=se.tolist(),tan_res=C.tan_res,elapsed=time.time()-st)
 (here/f'R{R}_tangent_{seed}.json').write_text(json.dumps(d,indent=2)+'\n');np.savez_compressed(here/f'R{R}_tangent_{seed}.npz',A=A);print(d,flush=True)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--r',type=float,required=True);p.add_argument('--H',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--n',type=int,default=8);a=p.parse_args();run(a.R,a.r,a.H,a.seed,a.n)
