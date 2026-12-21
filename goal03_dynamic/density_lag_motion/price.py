"""Motion by the stationary symmetric Dirichlet form, and signed contact combined only once."""
from static_motion import *
from grad import powers,charge,upper
def energy():
    table=old.load('density_phase_force/checked.json')
    d=json.loads(gzip.decompress((folder/'bins.gz').read_bytes()))
    b=unpack(d['G'])
    eight=rr.rbound(b)
    B4=upper(charge(F(table['full']['G']['gamma4']),eight),4)
    vec={k:powers(k,12)for k in 'FG'}
    center=json.loads((folder/'center.json').read_bytes())
    mass=F(old.load('density_prefix/flux.json')['mean'])
    raw=old.load('density_tail_visible/network.json')
    def m(k):return F(1-k)if k<2 else F(raw[str(k)]['central'][1])
    def moments(k):return sum(comb(k,j)*m(j)*mass**(k-j) for j in range(k+1))
    U4=upper(charge(moments(2),moments(4)),4)
    P4=F(old.load('density_hodge_second/checked.json')['P']['L4'])
    rem=F(old.load('density_hodge_product/checked.json')['Q'])
    fac1=10**6/(2*old.kernels(a0,b0)[0][0])
    def energy_contact(X):
        # (1/2) integral to X of (integral K)^2
        b=[F(1,2),-a0/3,a0*a0/8]
        return sum(t*s*X**(5+i+j)/(2*(5+i+j)) for i,t in enumerate(b)for j,s in enumerate(b))
    def drift(X):
        # integral of J(t)
        return sum((-a0)**j*X**(j+4)*(j+1)/fac(j+4)for j in range(3))
    assert a0<b0
    def vgrad(tag,Y,Y4):
        E=vec[tag]
        a=F(E['4'])*(U4+P4)*Y
        r,p=min((F(E[str(k)])*upper(Y**(k-4)*Y4**4,k),k)for k in range(4,13,2))
        return a+rem*r
    rows=table['rows'];N=len(rows);parts=Counter()
    for i,row in enumerate(rows):
        T=h*(N-i)/N
        S=T-h/N
        X,Y,X4=[F(row[j])for j in ('F','G','F4')]
        J=old.area(T,a0,b0)[1]-(old.area(S,a0,b0)[0] if S else 0)
        H=drift(T)-drift(S)
        q,b=min((x*X**2+z*X4**2,l) for l in range(20,70) for x,z in [old.cost(F(l,4))])
        parts['hodge']+=2*rem*old.sq(q+Y**2/24)*J
        parts['correction']+=2*(F(center['F'])*Y+F(center['G'])*X)*J
        for tag,M,N4 in [('F',Y,B4),('G',X,X4)]:
            gap=sum(old.sq(energy_contact(S+(T-S)*j/16)) for j in range(1,17))
            parts['diffusion_'+tag]+=F(vec[tag]['2'])*M*(T-S)*gap/16
            parts['transport_'+tag]+=vgrad(tag,M,N4)*H
    bill={t:old.fmt(v*fac1)for t,v in parts.items()}
    return dict(B4=old.fmt(B4),U4=old.fmt(U4),P4=old.fmt(P4),ball=old.fmt(rem),columns=bill,
                price=old.fmt(sum(parts.values())*fac1),gradients=vec)
def total():
    a=stat()
    b=energy()
    mult=[10**6*J0[i]/(2*old.kernels(a0,b0)[0][1-i])for i in (0,1)]
    lo,hi=map(F,a['mean'])
    assert 0<lo<=hi and 0<mult[0]<=mult[1]
    width=F(b['price'])+mult[1]*F(a['spread'])
    lower=mult[0]*lo-width
    higher=mult[1]*hi+width
    return dict(contact=a,motion=b,contact_weight=[old.fmt(mult[0],False),old.fmt(mult[1])],
                lower=old.fmt(lower,False),upper=old.fmt(higher),absolute=old.fmt(max(-lower,higher)))
if __name__=='__main__':
    z=json.loads(json.dumps(total()))
    print(json.dumps(z,indent=1))
    f=folder/'first.json'
    if '--write'in sys.argv:
        with f.open('x')as t:json.dump(z,t,indent=1);t.write('\n')
    else:assert json.loads(f.read_bytes())==z
