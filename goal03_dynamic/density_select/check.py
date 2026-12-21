"""Integer verification of the full H^{-1} norm after selected stationary controls."""
from choose import *
grid=10**46
def up(x):
    u=-((-x)//1)
    return u
def run():
    raw,control,coeff=initial()
    extra=[(bytes.fromhex(h),int(x)) for h,x in json.loads((here/'extra.json').read_bytes())]
    assert all(0<=b-a<=F('2e-30') for a,b in coeff.values())
    assert all(len(h)<=10 and c.mom(h)==c.zero and h==c.canon(h) for h,x in extra)
    assert len(set(h for h,x in extra))==len(extra) and not set(h for h,x in extra)&control.keys()
    for h,v in extra:
        add(raw,h,v)
        control[h]=v
    center=F(raw[b''],U)
    e=len(control)+20
    n=Counter()
    nz=Counter()
    g=Counter()
    # n = sum scaled squared nonconstant norm, including column and input errors.
    for H,z in raw.items():
        if not H:continue
        m=len(H)
        assert m<=12
        x=abs(z)+e
        num=x*x*c.mul(H)*500**m
        den=U*U*c.orbit(H)*prod(c.q[k] for k in H)
        ds=c.rate(H)*den
        n[m]+=(grid*500*num+ds-1)//ds
        g[m]+=(grid*num+den-1)//den
        nz[m]+=1
    h=j.root(F(sum(n.values()),grid))
    norm=j.root(F(sum(g.values()),grid))
    old=read('density_flow/threshold')['rows']['current']
    delta=F(old['partial'])
    assert delta==10**6*F(read('signed_caps/checked')['additional']['72']['partial_lower'])
    room=delta+center
    assert room>0
    cap=(room/h)**2
    return dict(unit='1e-6',fixed_orbits=len(coeff),controls=len(control),selected=len(extra),
        output_orbits_by_degree=dict(sorted(nz.items())),coefficient_units=U,error_units=e,
        center=[j.lower(center),j.upper(center+F(len(control),U))],sobolev=j.upper(h),
        rms=j.upper(norm),upper2_by_degree={p:j.upper(F(v,grid)) for p,v in sorted(n.items())},
        previous_cap=old['success_if_ZI_below'],partial_lower=j.lower(delta),
        margin_lower=j.lower(room),success_if_ZI_below=j.lower(cap),
        ZI_estimated=False,complete_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
