"""Independent deterministic and high-sample Gaussian check of local conditional log moments."""
from analytic_log_control import *
rng=np.random.default_rng(202612270462);dt=.001;n=16
M=oupath(realnoise(rng,3),np.array([realnoise(rng,3)for _ in range(n)]),dt)
zero=np.zeros((N,n+1,n+1))
z=exact_signed(M,dt,zero)
p=evaluate_logs(M,dt);q0=evaluate_logs(M[::-1],dt)
err=np.max(abs(z[:,:2]-(p-q0)/2));assert err<1e-10,err
C=covariances(dt);p=exact_signed(M,dt,C);q0=exact_signed(M[::-1],dt,C)
rerr=np.max(abs(p[:,:2]+q0[:,:2]));assert rerr<1e-10
# Direct conditional Gaussian moments of weighted defect-square at one time, batched MC independent of formulas.
a,b,c=1,1,1
v=np.diag(C[:,3:4,3:4].reshape(N,1)) if False else C[:,3,3]
r=(1-np.exp(-q*dt))/(q*np.sqrt(-np.expm1(-2*q*dt)/q));mu=M[3,:1]
D,O,diag,S,_=stats(mu,v,r*r)
res=[]
for _ in range(32):
 Y=mu+realnoise(rng,64)*np.sqrt(v)[None]
 d,o=centered_drift(Y[None]);res.extend(np.sum(r[None,:]**2*(abs(d[0])**2+abs(o[0])**2),axis=1))
res=np.asarray(res);se=res.std(ddof=1)/np.sqrt(len(res));zscore=abs(res.mean()-S[0])/se
assert zscore<6,(res.mean(),S[0],se)
print('PASS deterministic zero-variance log/control',err,'reversal',rerr,'local MC z',zscore,flush=True)
