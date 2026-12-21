"""Price D and the terminal block jointly in the same synchronous coupling."""
from cost import *
def tighten():
    lift()
    p=28
    rec=ph.read('transverse_tilt/extended')[str(p)]
    C=F(rec['HS'])**2+14*F(rec['op'])**2
    w=F(g.a.inputs['14']['s'])
    r=F('.00141911')
    s=F('.691')
    # E s^16 <= C (E s^(14*28/26))^(26/28)+r E s^15
    assert s**16>C*w**6*s**8+r*w**7*s**8
    g.a.inputs['16']['s']=str(s)
    return s

beta=F('.824')
v=sum(g.Q(x) for x in g.modes)
t=sum(K(x)*g.Q(x) for x in g.modes)/3
@cache
def mom(n):
    return sum(comb(n,j)*beta**(n-j)*v**(j//2)*prod(range(1,j,2)) for j in range(0,n+1,2))
@cache
def grad(n):return prod(range(3,n+2,2))*t**(n//2)
@cache
def poly(order):
    lookup={(1,0):F('1.974'),(3,0):F(-1,6),(0,1):F('.02'),(0,0):-F('2.974')*beta}
    z=Counter({(0,0):F(1)})
    for _ in range(order):
        n=Counter()
        for (i,j),m in z.items():
            for (k,l),c in lookup.items():n[i+k,j+l]+=m*c
        z=n
    return sum(c*mom(i)*grad(2*j) for (i,j),c in z.items())
def gauss_4():
    # Contract the spatial average of A^2 using first and higher Hermite chaoses.
    mu=poly(2)
    c=sum((g.Q(x)*(1/v+K(x)/t))**2 for x in g.modes)
    r=max(c,g.Q(zero)/v)
    assert r<1
    return root((1-r)*mu*mu+r*poly(4),4)
@cache
def costs(r):
    # name, coefficient, zero, transverse, gradient power (2=one T), Gaussian costs
    out=[]
    opts=[]
    for p in (2,4,6,8,10,12):
        x=gauss_4() if p==4 else root(poly(p),p)
        opts.append((F(1,p),x))
    out.append(('A',F(1),0,0,0,tuple(opts)))
    for a,b,c,name in [(1,0,F('1.974'),'W'),(1,2,F(1,2),'WZZ'),(2,1,F(1,2),'WWZ'),(3,0,F(1,6),'WWW')]:
        for l in range(a+1):
            rows=[]
            for p in ([4,6,8,10,12,14,18,24,32] if b else [2]):
                y=F(b,p)
                e=max(F(),F(l,2)+y-F(1,r))
                rows.append((y,rounded(power(mom(p),y)*power(122,e))))
            out.append((name,c*comb(a,l),a-l,l,0,tuple(rows)))
    rows=[]
    for p in [2,4,6,8,12,18,24]:
        e=max(F(),F(1,2)+F(1,p)-F(1,r))
        rows.append((F(1,p),rounded(root(grad(p),p)*power(122,e))))
    out.append(('gWgZ',F('.04'),0,1,1,tuple(rows)))
    out.append(('gWgW',F('.02')*power(122,F(r-1,2)),0,2,2,((F(),F(1)),)))
    return out

@cache
def pure(kind,k,j,u,zeroes,left):
    gg=tuple((b,v*u) for b,v in left)
    cost=power(ph.G(zero,zeroes*u)*prod(ph.G(b,v) for b,v in gg),1/u)
    return [(th,rounded(cost*x)) for th,x in gg_norm(kind,k,j,u,gg).items()]
@cache
def hybrid(kind,k,obs,ns):
    l=4 if kind=='quad' else 5
    width=6-l
    assert ns+len(obs)==2
    mult=Counter([zero]*l+list(obs))
    eta=F(3,4)-F(ns,16)
    out=Counter()
    for f in product(*(range(m+1) for b,m in mult.items())):
        moved=tuple((b,e) for b,e in zip(mult,f) if e and b!=zero)
        left=tuple((b,m-e) for (b,m),e in zip(mult.items(),f) if m>e and b!=zero)
        c=prod(comb(m,e) for m,e in zip(mult.values(),f))
        for j in range(width+1):
            base=sum(f)+j
            empty=base==8-ns
            for name,co,z,y,t0,options in costs(3-width):
                d=base+z+y
                vals=[]
                for R in (12,14,16):
                    v0=eta-F(d,R)
                    if v0<0:continue
                    cand={}
                    for de,gc in options:
                        rem=v0-de
                        if rem<0:continue
                        if empty:
                            prices=[(0,F(1,2) if j==2 else F(1))]
                        else:
                            if rem<max(F(width-j,16),F(1,64)):continue
                            prices=pure(kind,k,j,1/rem,l-f[0],left)
                        for th,x in prices:
                            w=rounded(gc*x)
                            if th not in cand or cand[th]>w:cand[th]=w
                    for th,y0 in cand.items():
                        vals.append(rounded(y0*g.move(R,f[0]+z,j+y,moved,t0+th)))
                    if not d:break
                assert vals,(kind,ns,name,d)
                out[name]+=rounded(c*co*min(vals))
    return out
def calculate():
    s=tighten()
    a,b=basis_table(True)
    x,data=collect(b)
    _,each=measure(data)
    sums=defaultdict(Counter)
    for tag,val in each.items():
        label=tag[-1]
        (k,obs),rest=g.prepare(label)
        ns=2-len(obs)
        marker=dminus(modes(label)[1])
        rate=val*marker*prod(sides(16,t) for t in rest)
        for kind in ('quad','field'):
            row=hybrid(kind,k,obs,ns)
            for term,price in row.items():
                sums[kind][term]+=rounded((5 if kind=='quad' else 1)*rate*price)
    old=json.loads((home/'cost.json').read_text(encoding='utf-8-sig'))
    other=F(old['projected_total'])+sum(F(old['residual'][k]) for k in ['Y3','marked','opposite'])
    tt={k:sum(u.values()) for k,u in sums.items()}
    return dict(root16=fmt1(s),gauss_4=fmt1(gauss_4()),
            costs={k:{j:fmt1(v) for j,v in u.items()} for k,u in sums.items()},
            parts={k:fmt1(z) for k,z in tt.items()},other=fmt1(other),upper=fmt1(other+sum(tt.values())))
if __name__=='__main__':print(json.dumps(calculate(),indent=1))
