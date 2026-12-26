"""Independent central cubic derivative identity for the OU polynomial.
Finite differences with 5-point exact cubic stencil, diagnostic rounding.
"""
from ou_cubic_lift import *
rng=np.random.default_rng(202612270316);dt=.0005;n=32;b=4
seed=realnoise(rng,b);xi=np.array([realnoise(rng,b)for j in range(n)])
h=realnoise(rng,b);g=np.array([realnoise(rng,b)for j in range(n)])
S,p0,p1=scoregrad(seed,xi,dt)
actual=dot(p0,h)+sum(dot(p1[j],g[j])for j in range(n))
e=.001
p=scoregrad(seed+e*h,xi+e*g,dt)[0];m=scoregrad(seed-e*h,xi-e*g,dt)[0]
p2=scoregrad(seed+2*e*h,xi+2*e*g,dt)[0];m2=scoregrad(seed-2*e*h,xi-2*e*g,dt)[0]
ref=(8*(p-m)-(p2-m2))/(12*e)
err=float(np.max(abs(actual-ref)));assert err<1e-9
seed[:,hidden]=0;xi[:,:,hidden]=0
val=scoregrad(seed,xi,dt)[0]
assert np.max(abs(val))<1e-12
res=dict(scope='diagnostic independent cubic polynomial derivative and A no all-visible triad check',max_derivative_abs_error=err,max_all_visible_score=float(np.max(abs(val))),status='PASS')
(here/'audit_cubic_grad.json').write_text(json.dumps(res,indent=2));print(res)
