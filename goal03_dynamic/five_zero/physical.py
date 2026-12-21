"""A conservative price for this isolated sector, from existing physical moments."""
from reverse import *
from math import prod
sys.path.insert(0,str(here.parent/'free_mean'))
from inputs import install,raw as read
a=install.set_angles()
power,rounded=a.power,a.rounded

def block(keys):
    # Unoriented momentum pairs remain distinct within a shell.
    mult=Counter(min(k,neg(k)) for k in keys)
    return tuple(sorted((tuple(sorted(map(abs,k))),n) for k,n in mult.items()))
@cache
def mode_orbit(k):
    assert k!=zero
    return len(frozenset(orbit(k)))//2
@cache
def G(k,p):
    # Log-convex interpolation of two consecutive even moments.
    j,piece=divmod(p/2,1)
    def even(l):
        m=factorial(l) if k!=zero else prod(range(1,2*l,2))
        return m*F(1000,q(k))**l
    return power(even(j),1-piece)*power(even(j+1),piece)

@cache
def displacement(r,z,marked):
    M=sum(y for k,y in marked)
    ratio=F(z+M,r)
    assert 0<ratio<=1
    if not M:return a.displacement(z,0,r,0)
    shells=Counter()
    for k,y in marked:shells[k]+=y
    orient=prod(power(F(y,shells[k]),F(y,2)) for k,y in marked)
    for k,y in marked:
        orient=min(orient,power(F(1,mode_orbit(k)),min(F(y,2),ratio)))
    frac=prod(power(F(y,2*M),F(y,2)) for k,y in shells.items())
    def price(t):
        grad=prod(power(F(1000,q(k)-2974),F(y,2*M)*t) for k,y in shells.items())
        return a.displacement(z,M,r,t)*grad
    return rounded(frac*orient*min(price(t) for t in {F(),min(M,2*ratio),F(M)}))

@cache
def bound(r,terms):
    n=sum(c for k,c in terms)
    assert 0<n<=r and r in (10,12)
    if r==10:assert n==10 and terms[0]==(zero,5)
    result=F()
    for choices in product(*(range(c+1) for k,c in terms)):
        d=sum(choices)
        if not d and r==10:continue
        coeff=prod(comb(c,f) for (_,c),f in zip(terms,choices))
        a0=sum(f for (k,c),f in zip(terms,choices) if k==zero)
        w=tuple(sorted((k,f) for (k,c),f in zip(terms,choices) if f and k!=zero))
        x=displacement(r,a0,w) if d else F(1)
        if n>d:
            g=prod(G(k,F(r*(c-f),n-d)) for (k,c),f in zip(terms,choices) if c>f)
            x*=power(g,F(n-d,r))
        result+=coeff*rounded(x)
    return rounded(result)

def force():
    b=read('paired_caps/witness')
    u=read('paired_caps/moments')
    v=F(b['flow']['4'])
    alpha=F(b['cn'])
    assert alpha==F('.66871')
    return {k:rounded(power(F(u['4'+s+'0']['upper']),F(1,4))+
            2*power(v/(2*n*(1+alpha*(k-2974)/1000)),F(1,4)))
            for k,s,n in zip(Q,'acd',[6,24,12])}

def history(label,f):
    times=defaultdict(list)
    deriv,=[q(k) for k,t in label if t==-2]
    for k,t in label:
        if t!=-2:times[t].append(k)
    times[-1]+=[zero]*5
    assert sum(map(len,times.values()))==9
    return rounded(f[deriv]*prod(bound(12,block(key)) for key in times.values()))

def run_physical():
    p=read('five_zero/measure')
    ref=read('five_zero/reverse')
    sums=Counter()
    f=force()
    for row in p['static_details']:
        z=row['opposites']
        hi=max(abs(F(y)) for y in row['combined'])
        legs=[tuple(x) for x in row['legs']]+[zero]*5
        sums[z,'static']+=hi*bound(10,block(legs))
    data,_=table()
    groups=parts(data)
    check=defaultdict(list)
    for (kind,cell,label),row in groups.items():
        z=opposites(label)
        m=estimate(row)
        check[z].append(m)
        sums[z,'drift']+=m[3]*history(label,f)
    for z,vals in check.items():
        assert interval(addall(vals)[2:])==ref['by_opposites'][str(z)]['variation']
    def report(use):
        t={k:sum(sums[z,k] for z in use) for k in ('static','drift')}
        t['upper']=sum(t.values())
        return {k:fmt(v,True) for k,v in t.items()}
    return dict(scope='J_5 only including x<0, standalone triangle bound, not a P0 calculation',
                Dminus_L4={k:fmt(v,True) for k,v in f.items()},
                by_opposites={z:report([z]) for z in range(3)},total=report(range(3)),
                new_draws=0,gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(run_physical(),indent=1))
