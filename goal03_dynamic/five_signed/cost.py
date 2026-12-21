"""Price each propagated defect against the same physical marginal inputs."""
from focus import *
from itertools import combinations
assert __debug__
@cache
def cone(k,gg,rho):
    # Euclidean length of the Gaussian modes available for contraction with D.
    t=[F(1)]+[F()]*8
    extra=Counter()
    for z,v in gg:extra[min(z,neg(z))]+=v
    cov=Counter(min(z,neg(z)) for p,r,d in pairs(k) for z in (p,r))
    for z,n in cov.items():
        b=n*g.Q(z)*(1+extra[z]/F(2))
        for j in range(1,9):t[j]+=b*t[j-1]
    t=[x*factorial(i) for i,x in enumerate(t)]
    return power(g.log_interp(t,rho),1/rho)
@cache
def gg_norm(kind,k,j,u,gg):
    if kind=='plain' or (kind=='field' and j==1):return {0:F(1)}
    if kind=='field':return {0:cone(k,gg,u)}
    if (j==0 and u<=6) or (j==1 and u<=12) or j==2:
        return g.gaussian(k,j,u,gg)
    if j==1:
        assert u<=16
        return {0:cone(k,gg,u)}
    assert j==0 and u<=8
    return {0:cone(k,gg,2*u)**2/2}

@cache
def priceblock(kind,k,obs,l,r,signed=False):
    mult=Counter([zero]*l+list(obs))
    width={'quad':2,'field':1,'plain':0}[kind]
    assert l>=1
    n=sum(mult.values())+width
    out=F()
    for f in product(*(range(m+1) for b,m in mult.items())):
        moved=tuple((b,e) for b,e in zip(mult,f) if e and b!=zero)
        left=tuple((b,m-e) for (b,m),e in zip(mult.items(),f) if m>e and b!=zero)
        c=prod(comb(m,e) for m,e in zip(mult.values(),f))
        for j in range(width+1):
            d=sum(f)+j
            if signed and d==0:
                assert l%2
                continue
            candidates=[]
            for R in (10,12,14,16):
                rem=F(n,r)-F(d,R)
                if rem<0 or (rem==0 and d<n):continue
                if d==n:
                    candidates.append(g.move(R,f[0],j,moved,0)/(2 if j==2 else 1))
                    continue
                u=1/rem
                if width-j and (u>F(16,width-j)):continue
                gg=tuple((b,v*u) for b,v in left)
                cost=power(ph.G(zero,(l-f[0])*u)*prod(ph.G(b,v) for b,v in gg),rem)
                for theta,x in gg_norm(kind,k,j,u,gg).items():
                    candidates.append(cost*x*g.move(R,f[0],j,moved,theta))
                if not d:break
            out+=rounded(c*min(candidates))
    return out
@cache
def sides(r,decor):
    x=F()
    n=sum(v for b,v in decor)
    assert n in (1,2)
    if r in (12,14):return g.small(r,decor)
    assert r in (10,16)
    for f in product(*(range(v+1) for b,v in decor)):
        d=sum(f)
        c=prod(comb(m,e) for (b,m),e in zip(decor,f))
        obs=tuple((b,e) for (b,m),e in zip(decor,f) if e)
        val=ph.displacement(r,0,obs) if d else F(1)
        if d<n:
            val*=power(prod(ph.G(b,F((m-e)*r,n-d)) for (b,m),e in zip(decor,f) if e<m),F(n-d,r))
        x+=rounded(c*val)
    return x

@cache
def hist(kind,k,old,d,scores,l,two):
    n={'field':1,'quad':2,'plain':0}[kind]+len(old)+l
    m=sum(v for decor in scores for b,v in decor)
    assert n+m==(8 if two else 7)
    best=[]
    for r,v in ([(16,16)] if two else [(10,10),(10,12),(12,12)]):
        u=1-F(n,r)-F(m,v)-F(int(two),4)
        assert F(1,4)<=u<=F(1,2)
        drift=power(g.current()[d],4*u-1)*power(dminus(d),2-4*u)
        field=priceblock(kind,k,old,l,r)
        best.append(rounded(drift*field*prod(sides(v,decor) for decor in scores)))
    return min(best)
def point(label,dc):
    (k,obs),rest=g.prepare(label)
    score=tuple(rest)
    d=modes(label)[1]
    def fee(kind,old,l,two=True):
        return hist(kind,k,old,d,score,l,two)
    z=Counter()
    z['Y3']=20*fee('quad',obs,3,False)
    z['D0']=5*dc[1][0]*fee('quad',obs,4)
    z['pair']=dc[2][0]*fee('field',obs,5)
    for j,x in enumerate(obs):
        z['marked']+=dplus(q(x))*fee('quad',obs[:j]+obs[j+1:],5)
    split,=[b for b,t in label if t==-3]
    active=[b for b,t in label if t==-1]
    for j,x in enumerate(active):
        for p,r,d0 in pairs(split):
            if neg(x) not in (p,r):continue
            rest2=active[:j]+[r if neg(x)==p else p]+active[j+1:]
            z['opposite']+=2*fee('plain',g.normal(split,tuple(rest2))[1],5,False)
    return z

def report():
    root16=lift()
    a,b=basis_table(True)
    s,t=collect(b)
    assert conservation(b,s,t)==56
    dc=force_cost()
    _,each=measure(t)
    out=Counter()
    split=defaultdict(Counter)
    for tag,c in each.items():
        row=point(tag[-1],dc)
        for name,val in row.items():
            x=rounded(c*val)
            out[name]+=x
            split[modes(tag[-1])[0]][name]+=x
    p=project(a,s)
    def price(x):return {k:fmt1(v) for k,v in x.items()}
    total=sum(out.values())+sum(v for v,w in p.values())
    return dict(scope='J5 standalone',s16=fmt1(root16),
                drift={k:dict(upper=fmt1(v),terms=list(map(fmt1,u))) for k,(v,u) in dc.items()},
                residual=price(out),residual_total=fmt1(sum(out.values())),
                by_split={k:price(w) for k,w in split.items()},
                projected={k:w for k,(v,w) in p.items()},projected_total=fmt1(sum(v for v,w in p.values())),
                upper=fmt1(total))
if __name__=='__main__':print(json.dumps(report(),indent=1))
