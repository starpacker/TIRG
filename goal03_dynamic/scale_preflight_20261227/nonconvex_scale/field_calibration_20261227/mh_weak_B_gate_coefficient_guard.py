"""Error transfer from coefficient intervals to signed gate-line integral.
Test with rounded rationals on actual original Fourier force lines."""
from mh_weak_B_gate_midpoint_bv import *
def guard(c,p,cf,pf):
 dc=[abs(v-I(float(a))).b for v,a in zip(c,cf)]
 dp=[abs(v-I(float(a))).b for v,a in zip(p,pf)]
 # beta is globally 1-Lipschitz and ≤1, no root conditioning necessary.
 eP=sum(e*abs_moment(i)for i,e in enumerate(dp))
 eC=sum(abs(I(float(a)))*e*abs_moment(i+j)for i,a in enumerate(pf)for j,e in enumerate(dc))
 return eP+eC
if __name__=='__main__':
 out=[]
 for scale,c,p in make_lines():
  rr,_,_=fast_integrate(c,p)
  cf=[float(v.mid)for v in c];pf=[float(v.mid)for v in p]
  # Treat rounded float numbers as exact dyadic coefficients for the comparison.
  rd=lambda v:I(v)
  ff,_,_=fast_integrate(list(map(rd,cf)),list(map(rd,pf)))
  err=guard(c,p,cf,pf);u=ff+rng(-err,err)
  assert u.a<=rr.b and u.b>=rr.a
  out.append(dict(scale=float(scale),exact_interval=bounds(rr),rounded_interval=bounds(ff),coefficient_error_upper=nextafter(float(err.b),inf),guarded_interval=bounds(u)))
  print(out[-1],flush=True)
 (Path(__file__).parent/'MH_WEAK_B_GATE_COEFFICIENT_GUARD.json').write_text(json.dumps(dict(scope='rigorous coefficient perturbation transfer for exact rational line; no FFT outer source rounding claim',rows=out),indent=2)+'\n')
