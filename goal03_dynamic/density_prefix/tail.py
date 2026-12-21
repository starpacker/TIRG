"""Integer/rational envelope for the equal-prior posterior curvature tail."""
from flux import F,fmt,ur,here,json
from math import comb
def load(name):
    return json.loads((here.parent/name).read_bytes())
def poly(l,d,m,C,c,n):
    # coeff of (l-2h)^2*(C+h^2/c)-2lh(l-2h)m-(lh)^2/d
    a=[C*l*l,-4*C*l-2*l*l*m,4*C+l*l/c+4*l*m-l*l/d,-4*l/c,4/c]
    lower=F(10**6)
    for i in range(n):
        local=[sum(a[k]*comb(k,j)*F(i**(k-j),n**k) for k in range(j,5)) for j in range(5)]
        b=[sum(local[j]*F(comb(k,j),comb(4,j)) for j in range(k+1)) for k in range(5)]
        lower=min(lower,*b)
    assert lower>0
    return lower
def report():
    v=load('density_prefix/flux.json')
    sigma=F(load('density_mark_center/mass_checked.json')['sigma'])
    mg=F(load('hodge_force/checked.json')['i_(D-U) H']['total_energy_upper'])
    vg=F(load('density_multiplier_t/inputs.json')['variance'])
    delta=F(v['var'])+sigma*ur(F(v['m4']))
    tau2=mg+sigma*ur(vg)
    T=F('.016'); c=T/4;l=F('3.4'); d=F('.0245'); C=F('.0054')
    low=poly(l,d,F(v['mean']),C,c,2048)
    residual=l*tau2+d*delta+C
    base=load('density_stationary/checked.json')['camera_KL_nats']
    margin={}
    for cam in 'AB':
        a=F(base[cam]['I_0_ss'][1])/T-residual
        margin[cam]=fmt(a-F(1,10**18))
    return dict(T=fmt(T),sigma=fmt(sigma),tau2=fmt(tau2),delta=fmt(delta),
                bernstein_lower=fmt(low-F(1,10**18)),rate=fmt(residual),tail=fmt(residual*T),
                four_JS_rate_for_improvement=margin)
if __name__=='__main__':
    out=report();print(json.dumps(out,indent=1))
    if (here/'tail.json').exists(): assert out==load('density_prefix/tail.json')
