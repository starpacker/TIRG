"""Exact outward trace upper for actual fourth-chaos moment metric.
Nominal exact rational inverse plus previously certified covariance interval allowance."""
from quartic_camera_stationarity_basis import *
from fractions import Fraction as F
from math import factorial,prod,isqrt
D=10**20
def run():
    trace=F();pairs=0;orbits=set();modes=sorted(S.camera('A'))
    # Existing reference score proof: exact nominal inverse, spectral norm <=5000,
    # covariance perturbation 3.1e-18, so actual inverse tensor quadratic <=1+1e-13.
    for W in combinations_with_replacement(modes,4):
        if any(sum(k[j]for k in W)for j in range(3)):continue
        m=prod(factorial(v)for v in Counter(W).values())
        R=[S.inv(S.rates[k])for k in W];M=[]
        for r in R:
            assert max(abs(x)for x in r.flat)<5000
            M.append(np.array([int((x*D)//1)for x in r.flat],dtype=object).reshape(5,5))
        groups=defaultdict(list)
        for t in product(range(5),repeat=4):
            k,s=canon(W,t)
            if s:groups[k].append((t,s));orbits.add(k)
        z=0;p=0
        for L in groups.values():
            for t,s in L:
                for u,v in L:
                    z+=s*v*prod(M[j][t[j],u[j]]for j in range(4));p+=1
        upper=F(z,D**4)+F(p*4*5001**3,D)
        assert upper>0
        trace+=upper/m;pairs+=p
    strict=trace*F(10000000001,10000000000) # conservative factor 1+1e-10 from prior 1e-13 covariance audit
    assert len(orbits)==427
    # example conservative uniform raw-moment error delta sufficient for norm error <=.022
    delta=F(6,10**10);fee2=strict*len(orbits)*delta*delta;assert fee2<F(22,1000)**2
    r=dict(scope='strict sufficient raw moment metric trace and uniform error allowance, unscaled actual weak coefficient; no signed moments supplied',n_orbits=len(orbits),pairs=pairs,trace_upper=str(strict),trace_upper_display=float(strict),uniform_error=str(delta),norm_error_upper_squared=str(fee2),norm_error_upper_display=float(fee2)**.5)
    (here/'certify_quartic_metric_trace.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
if __name__=='__main__':run()
