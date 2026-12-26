from implicit_exp_mlmc import *
from fast_defect import fast
import implicit_exp_mlmc as imp
imp.defect=fast
rng=np.random.default_rng(202612270528);X,H=initial(realnoise(rng,4));H=.1*X;z=realnoise(rng,4);dt=.004
Y,J,*_=imp.imp_step(X,H,z,dt,tol=1e-13)
e=1e-5
yp,*_=imp.imp_step(X+e*H,np.zeros_like(H),z,dt,rho=e,tol=1e-13)
ym,*_=imp.imp_step(X-e*H,np.zeros_like(H),z,dt,rho=-e,tol=1e-13)
err=np.max(abs((yp-ym)/(2*e)-J));assert err<1e-8
a,b,c=kernels(dt);a2,b2,c2=kernels(2*dt);ce=np.max(abs(c2*c2-c*c*(1+a*a)))
assert ce<1e-15
# contraction of implicit update with same z, W=h q/(e^(qh)-1)
W=dt*q/np.expm1(q*dt)
delta=realnoise(rng,4)[None]*.001
Other,*_=imp.imp_step(X+delta,H,z,dt,tol=1e-13)
ratio=np.max(np.sqrt(np.sum(W*abs(Other-Y)**2,axis=-1)/np.sum(W*abs(delta)**2,axis=-1)))
assert ratio<=1/(1+dt)+1e-8
out=dict(scope='independent finite-difference and contraction identity numerical audit on original drift',tangent_max_error=float(err),OU_composition_max_error=float(ce),observed_contraction_ratio=float(ratio),proven_upper=1/(1+dt),weight_min=float(W.min()))
print(json.dumps(out,indent=2));(Path(__file__).resolve().parent/'audit_implicit.json').write_text(json.dumps(out,indent=2)+'\n')
