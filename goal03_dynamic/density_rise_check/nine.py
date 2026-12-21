"""Joint rank-nine projection with at least three zero labels, including a supplied seventh trial."""
from peaks import *
Qk=np.array([int(500*Q[i])for i in modes])
def trial(space):
    f0=hashlib.sha256();g0=hashlib.sha256()
    with (space/'out7').open('rb')as f,(space/'ans7_7').open('rb')as g:
        while block:=f.read(40*8192):
            raw=g.read(len(block))
            f0.update(block);g0.update(raw)
            for r in range(0,len(raw),40):
                H=block[r:r+7]
                if Z in H:
                    v=int.from_bytes(raw[r:r+16],'little',signed=True)*500
                    s=int(sum(Qk[x]for x in H))
                    yield H,v//s,-(-v//s)
    assert f0.hexdigest()==read('density_seven/checked')['sha256']
    assert g0.hexdigest()==read('density_pair7/checked')['sha256']
def all7(space):
    terms={h:x for h,x in select(space,7)}
    for H,a,b in trial(space):
        c=terms.pop(H,None)
        if c is not None:a+=c;b+=c+2
        yield H,a,b
    assert not terms
@cache
def triple(x,minimum):
    out=[]
    for i,p in enumerate(modes):
        for j in range(i,123):
            k=num.get(plus(modes[x],opp(p),opp(modes[j])),-1)
            if k<j:continue
            U=bytes((i,j,k))
            if U.count(Z)<minimum:continue
            b=1 if i==k else 3 if i==j or j==k else 6
            out.append((U,b))
    return out
def rise7(stream):
    T=defaultdict(lambda:[0,0])
    count=0
    for H,a,b in stream:
        s=H.count(Z)
        if s==1:
            K=bytes(sorted(H+bytes([Z,Z])))
            t=(3*(7-s)+s)*500
            u=T[K]
            u[0]-=t*b;u[1]-=t*a
            count+=1
            continue
        for x,f in Counter(H).items():
            rem=H.replace(bytes([x]),b'',1)
            minimum=max(0,3-rem.count(Z))
            for U,k in triple(x,minimum):
                out=collapse(rem+U)
                y=T[out]
                v=f*k*500
                y[0]-=b*v;y[1]-=a*v
                count+=1
    return T,count
def add8(T,stream):
    for H,x in stream:
        s=H.count(Z)
        if s<2:continue
        assert s==2
        K=bytes(sorted(H+bytes([Z])))
        u=T[K]
        v=206*6*(2*(8-s)+s)
        u[0]-=v*(x+2);u[1]-=v*x
def check(T):
    den=3000*10**18
    totals=Counter();high=Counter();ct=Counter();best=[]
    for H,(l,r)in T.items():
        assert l<=r and H.count(Z)>=3 and len(H)==9
        q=[int(Qk[t])for t in H]
        d=den**2*orbit(H)*prod(q)*sum(q)
        u=10**48*500**10*prod(factorial(t)for t in Counter(H).values())
        y=max(0,l,-r)**2*u//d
        z=-(-(max(abs(l),abs(r))**2*u)//d)
        ct[H.count(Z)]+=1
        totals[H.count(Z)]+=y
        high[H.count(Z)]+=z
        best.append((y,H))
    best.sort(reverse=True)
    lower=sum(totals.values())
    def interval(a,b):
        return [fmt(isqrt(a)),fmt(isqrt(b)+1)]
    return dict(terms=len(T),layers={str(j):[ct[j]]+interval(totals[j],high[j]) for j in sorted(ct)},
            all=interval(lower,sum(high.values())),
            best_prefix={str(n):fmt(isqrt(sum(y for y,H in best[:n])))for n in [1,10,100,1000,10000]},
            residual_after_free={str(n):fmt(isqrt(sum(y for y,H in best[n:])))for n in [1,10,100,1000,10000]},
            top=[[H.hex(),fmt(isqrt(y))]for y,H in best[:10]])
def solve(space):
    T,n=rise7(all7(space))
    pure=check(T)
    print('alone',pure['all'],n,flush=True)
    add8(T,select(space,8))
    combined=check(T)
    print('joint',combined['all'],combined['residual_after_free'],flush=True)
    return dict(unit='1e-6',emissions=n,alone=pure,combined=combined)
if __name__=='__main__':dump(solve(Path(sys.argv[1])),'nine.json')
