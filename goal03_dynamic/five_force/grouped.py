"""All paired modes via the visible radial tilt, including overlap and opposite pairs."""
from screen import *
from collections import defaultdict
assert __debug__

@cache
def normal(k,obs):
    # Rotate the split and visible factors together.
    return min((orbit(k)[i],tuple(sorted(min(orbit(z)[i],neg(orbit(z)[i])) for z in obs)))
               for i in range(48))
def Q(k):return F(1000,q(k))
def Ghalf(k,a0):
    if not a0:return F(1)
    return ph.G(k,a0)

def quad(items):
    # Sum d*G_p G_r, each unordered pair once, d^2 included in the edge square.
    # Each vertex has degree <=2. Store only the squared edge weights.
    nbr=defaultdict(dict)
    V=F()
    for p,r,w in items:
        assert p!=r and p!=neg(r)
        V+=w
        for x,y in ((p,neg(r)),(r,neg(p))):
            assert y not in nbr[x]
            nbr[x][y]=nbr[y][x]=w/16
    assert max(map(len,nbr.values()))<=2
    row={k:sum(g.values()) for k,g in nbr.items()}
    assert sum(row.values())==V/4
    # trace(H^4), trace(H^6) for a union of paths.
    tr4=sum(r*r for r in row.values())+2*sum(prod(g.values()) for g in nbr.values() if len(g)==2)
    tr6=sum(w*((row[x]+row[y]-w)**2+(row[x]-w)*(row[y]-w))
            for x,g in nbr.items() for y,w in g.items())
    return [F(1),V,2*V**2+128*tr4,6*V**3+1152*V*tr4+12288*tr6]

@cache
def tilt(k,gg):
    extra=Counter()
    for z,v in gg:extra[min(z,neg(z))]+=v
    def value(z):return Q(z)*(1+F(extra[min(z,neg(z))],2))
    free=pairs(k)
    b2=quad([(p,r,value(p)*value(r)) for p,r,_ in free])
    mix=[]
    for th in (0,1):
        table={l:R for p,r,d in free for l,R in ((p,r),(r,p))}
        seen=Counter()
        term=[]
        for p,r in table.items():
            w=F(1000,q(p)-2974)**th
            seen[min(r,neg(r))]+=w*value(r)
            if p<neg(p) and neg(p) in table:
                l=table[neg(p)]
                term.append((r,l,4*w*w*value(r)*value(l)))
        t=[F(1)]+[F()]*6
        for v in seen.values():
            for j in range(1,7):t[j]+=t[j-1]*v
        mix.append(([x*factorial(j) for j,x in enumerate(t)],quad(term)))
    return b2,mix

@cache
def gaussian(k,j,rho,gg):
    if j==2:return {0:F(1,2)}
    b2,mix=tilt(k,gg)
    if j==0:return {0:power(log_interp(b2,rho),1/rho)}
    y={}
    for t,(A,B) in enumerate(mix):
        r=max(F(1),rho/2)
        x=power(log_interp(A,2*r),1/r)
        z=power(log_interp(B,r),1/r)
        y[t]=power((x+z)/2,F(1,2))
    return y

@cache
def move(R,z,j,obs,t):
    m=sum(n for b,n in obs)
    M=m+j
    d=z+M
    if not d:return F(1)
    if not m:return a.displacement(z,M,R,t)
    # An orbit of signed directions may contain only one represented mode
    # per real pair in the list. Normalize at the level of complete orbits.
    O=Counter()
    for b,n in obs:O[tuple(sorted(map(abs,b)))]+=n
    omega=prod(power(F(n,O[tuple(sorted(map(abs,b)))]),F(n,2)) for b,n in obs)
    for b,n in obs:omega=min(omega,power(F(1,ph.mode_orbit(b)),min(F(n,2),F(d,R))))
    coeff=omega*prod(power(F(n,2*m),F(n,2)) for o,n in O.items())
    def charge(h):
        g=prod(power(F(1000,q(o)-2974),h*F(n,2*m)) for o,n in O.items())
        return g*a.displacement(z,M,R,t+h)
    return rounded(coeff*min(charge(y) for y in (F(),min(F(m),max(F(),F(2*d,R)-t)),F(m))))

@cache
def bound_group(k,obs,r,signed):
    n=7+len(obs)
    table=list(Counter((zero,)*5+obs).items())
    sums=[F()]*3
    for f in product(*(range(m+1) for b,m in table)):
        w=tuple(sorted((b,e) for (b,m),e in zip(table,f) if e and b!=zero))
        g=tuple(sorted((b,m-e) for (b,m),e in zip(table,f) if e<m and b!=zero))
        c=prod(comb(m,e) for (b,m),e in zip(table,f))
        assert table[0][0]==zero
        for j in range(3):
            d=sum(f)+j
            if signed and not d:continue
            vals=[]
            for R in (4,6,8,10,12,14):
                rem=F(n,r)-F(d,R)
                if rem<0 or (rem==0 and d<n):continue
                if d==n:
                    assert j==2
                    vals.append(move(R,f[0],j,w,0)/2)
                    continue
                if (j==0 and rem<F(1,6)) or (j==1 and rem<F(1,12)):continue
                u=1/rem
                g0=Ghalf(zero,(5-f[0])*u)
                gg=tuple((b,v*u) for b,v in g)
                gg0=power(g0*prod(Ghalf(b,v) for b,v in gg),rem)
                for th,rate in gaussian(k,j,u,gg).items():
                    vals.append(gg0*rate*move(R,f[0],j,w,th))
                if d==0:break
            if not vals:return None
            sums[j]+=rounded(c*min(vals))
    return sums

def prepare(label):
    times=defaultdict(list)
    k,=[b for b,t in label if t==-3]
    for b,t in label:
        if t not in (-2,-3):times[t].append(b)
    return normal(k,tuple(times.pop(-1,[]))),[block(b) for b in times.values()]

@cache
def current():
    ref=ph.read('paired_caps/narrow')
    single=ph.read('free_mean/single')
    return {k:rounded(F(single[str((k-2974)//1000)][0])+2*F(v))
            for k,v in zip([11974,20974,47974],ref['marginal_v2_norm'])}

def charge(label,stat,force):
    (k,obs),rest=prepare(label)
    j=7+len(obs)
    if stat:
        assert not rest and j==10
        return (10,0),bound_group(k,obs,10,True)
    assert j+sum(c for ar in rest for b,c in ar)==9
    t,=[q(k) for k,i in label if i==-2]
    vals=[]
    for r in (10,11,12,13,14):
        for v in ([12,14] if rest else [12]):
            y=1-F(j,r)-F(9-j,v)
            if not F(1,4)<=y<=F(1,2):continue
            a0=4*y-1
            c=power(current()[t],a0)*power(force[t],1-a0)
            other=prod(small(v,b) for b in rest)
            group=bound_group(k,obs,r,False)
            if group is not None:
                trial=[rounded(c*other*g) for g in group]
                vals.append((sum(trial),(r,v),trial))
    assert vals
    return min(vals)[1:]

@cache
def small(r,terms):
    n=sum(c for k,c in terms)
    if r==12:return bound(r,terms)
    assert n in (1,2) and r==14
    total=F()
    for f in product(*(range(c+1) for k,c in terms)):
        d=sum(f)
        m=prod(comb(c,v) for (k,c),v in zip(terms,f))
        w=tuple(sorted((k,v) for (k,c),v in zip(terms,f) if v))
        x=ph.displacement(r,0,w) if d else F(1)
        if d<n:
            g=prod(ph.G(k,F(r*(c-v),n-d)) for (k,c),v in zip(terms,f) if c>v)
            x*=power(g,F(n-d,r))
        total+=rounded(m*x)
    return total

def price_all(rows,stat):
    force=ph.force()
    amount=Counter()
    kinds=defaultdict(Counter)
    used=Counter()
    for key,v in rows.items():
        label=key if stat else key[-1]
        k,=[q(b) for b,t in label if t==-3]
        if stat:u=max(v.values())
        else:
            co=list(map(coeff,v.values()))
            u=sum(map(max,zip(*co)))/(N+1)
        tag,charges=charge(label,stat,force)
        used[str(tag)]+=1
        for t,x in zip(('GG','GW','WW'),charges):
            y=rounded(u*x)
            amount[t]+=y
            kinds[k][t]+=y
    def output(val):return dict(upper=fmt(sum(val.values()),True),by_term={k:fmt(x,True) for k,x in val.items()})
    return dict(total=output(amount),by_split={k:output(s) for k,s in kinds.items()},choices=used)
def final():
    stat,lag=basis_table()
    return dict(static=price_all(stat,True),drift=price_all(lag,False),new_draws=0)
if __name__=='__main__':print(json.dumps(final(),indent=1))
