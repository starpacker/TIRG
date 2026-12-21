"""Charge all displacement orders after stationary integration by parts."""
from probe import *
@cache
def sums(z,ha):
    m=Counter({(0,0):F(1)})
    for k in (F(),)*z+ha:
        m.update({(b+1,r+k):u*(k+S.m) for (b,r),u in m.items() if b<7})
    return {(b,r,b0-b):u/fac(b) for b0 in [len(ha)+z] for (b,r),u in m.items() if b}
@cache
def supports(p):
    return tuple((F(a),F(b)) for _,_,_,a,b in A.planes[str(p)])
def joint(raw):
    c=Counter()
    agg=defaultdict(Counter)
    for H,v in raw.items():
        if H and v:
            z,ha,r=meta(H)
            c[z,ha]+=v*v*r
    for s,mass in c.items():
        for (j,r,d),e in sums(*s).items():
            agg[j][r,d]+=mass*e
    out={}
    for j,row in agg.items():
        for p in range(j+j%2,2*j+1,2):
            if j==p and any(d for r,d in row):continue
            u=F(j,p-j) if p>j else F(1)
            # Gaussian Wick terms of distinct orders are orthogonal.
            w=Counter()
            for (r,d),z in row.items():w[r]+=z*u**d
            # Round once before the support scan.
            w={F(r,j):F(ceil(x*10**30),10**30) for r,x in w.items()}
            S0=F(A.inputs[str(p)]['s'])
            fac1=S0**(2*j-p)
            def price(index):
                a,b=supports(p)[index]
                return fac1*sum(v*(a*b)/(b+r*a) for r,v in w.items())
            def probe(index):
                a,b=map(float,supports(p)[index])
                return sum(float(v)*(a*b)/(b+float(r)*a) for r,v in w.items())
            k=min(range(len(supports(p))),key=probe)
            x=root(price(k))
            out[j]=min((x,p,k),out.get(j,(10**6,)))
    return out
def cert(key,control):
    names=key.split('+')
    raw=assemble(names,control)
    split=price_rows(raw)
    costs=joint(raw)
    best={j:min(F(y),costs[j][0]) if j in costs else F(y) for j,y in split['by_rank'].items()}
    # Certificates enclose the seven coefficients at 31 decimal places.
    # An independent elementary bound handles the interval radii.
    assert all(F(bounds[u][1])-F(bounds[u][0])<=F('1e-31') for u in names)
    assert sum(1/x for x in S.q.values())<4 and F(A.inputs['8']['s'])<=1
    debit=F('1e-14')
    assert debit>len(names)*F('1e-31')*unit*12*3**7*(2+105*4**4)
    dev=sum(best.values())+debit
    center=raw[()]
    ret=unit*F(read('zero_bridge/physical')['physical_partial_lower'])+center-dev
    return dict(orbits=sum(bool(v) for v in raw.values()),center=[lower(center),upper(center)],debit=upper(debit),
      by_rank={k:upper(v) for k,v in best.items()},error=upper(dev),
      subtotal_lower=lower(ret),split=split,
      joint={k:[upper(v),p,i] for k,(v,p,i) in sorted(costs.items())})
def run():
    extend()
    w=json.loads((here/'controls.json').read_bytes())
    d={}
    for label,c in w.items():
        d[label]=cert(label,c)
        if '--progress' in sys.argv:print(label,d[label]['error'],d[label]['subtotal_lower'],file=sys.stderr,flush=True)
    return dict(unit='1e-6',partial=True,gate_D=False,rows=d)
if __name__=='__main__':print(json.dumps(run(),indent=1))
