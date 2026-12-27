"""Independent positive exponential convolution series audit of all used second OU kernels."""
import fixed_witness_ou_second_operator as op
import math,json
from pathlib import Path
old=op.f2;seen={}
def exact_formula(a,b,c,t):
    m=max(a,b,c);v=sorted([(m-a)*t,(m-b)*t,(m-c)*t]);x,y=v[1:]
    # positive series; one variable zero. h_n=x*h_(n-1)+y^n.
    s=.5;h=1.;yp=1.;den=2.
    for n in range(1,81):
        yp*=y;h=x*h+yp;den*=n+2;s+=h/den
    return math.exp(-m*t)*t*t*s
def wrap(a,b,c,t):
    k=(*sorted((a,b,c)),t)
    if k not in seen:
        u=old(*k);v=exact_formula(*k);seen[k]=(u,v)
    return seen[k][1]
op.f2=wrap
W=op.Duhamel(op.RefChain(.001));p=op.build2(W)
err=max(abs(a-b)for a,b in seen.values());rel=max(abs(a-b)/b for a,b in seen.values()if b)
out=dict(scope='all actual OU second-semigroup time kernels, independent positive series numerical replay; not interval rounding certificate',n=len(seen),max_absolute_error=err,max_relative_error=rel,max_rate_time=max((max(k[:3])-min(k[:3]))*k[3]for k in seen),coeff_counts=list(map(len,p)))
assert err<1e-15 and rel<1e-11
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
