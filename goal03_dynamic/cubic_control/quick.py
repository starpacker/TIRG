"""One-shot certificate in a compressed Fourier basis."""
from lift import *
from math import isqrt
T=10**35
def orbit(v):
    if not v:return 1
    o=0
    for i in v:
        if first[i]==v[0]:o|=hits[i]
    n=sum(bytes(sorted(v.translate(g)))==v for g in subset(o))
    assert 48%n==0
    return 48//n
def collect(D,den):
    R=Counter()
    actual=0
    den2=den*den
    top=T*10**12
    for U,c in D.items():
        if not c or not U:continue
        actual+=1
        z=U.count(Z)
        p=tuple(sorted(q[x] for x in U if x!=Z))
        assert len(U)<=10 and len(p)<=8
        n=top*c*c*mul(U)*500**len(U)
        d=orbit(U)*prod(p)*1487**z*den2
        R[z,p]+=(n+d-1)//d
    return R,actual
def jets(z,h):
    C=Counter({(0,0):1})
    for t in h:C.update({(b+1,r+(t-1487)//500):v*t for (b,r),v in C.items()})
    return {(b,r,g,len(h)+z):p*1487**g*comb(z,g) for (b,r),p in C.items() for g in range(z+1) if b+g}
def mass(R):
    J=defaultdict(Counter)
    for (z,h),v in R.items():
        for (b,r,g,n),x in jets(z,h).items():
            J[b+g][b,r,n-b-g]+=v*x
    return J
def rows(J):
    for i,row in J.items():
        for p in range(i+i%2,min(2*i,14)+1,2):
            if p<=i:continue
            M=Counter()
            den=500**i*factorial(i)*T*(p-i)**10
            for (b,r,d),x in row.items():M[b,r]+=x*i**d*(p-i)**(10-d)
            yield i,p,{k:F(x,den) for k,x in M.items()}
def get():
    cols,coeff=assemble_input()
    data=json.loads((here/'controls.json').read_bytes())
    assert [u.hex() for u in cols]==[u for u,x in data]
    c=[int(x) for u,x in data]
    raw,d=expanded(cols,coeff,c)
    return raw,d,c
def run():
    raw,d,c=get()
    R,ng=collect(raw,d)
    center=F(raw[b'']*10**6,d)
    J=mass(R)
    byz=Counter()
    for (z,h),x in R.items():byz[len(h)+z,z]+=x
    dev=F('1e-11')
    assert sum(1/x for x in S.q.values())<4 and F(j.A.inputs['8']['s'])<=1
    assert dev>=80*F('2e-30')*10**6*400*3**7*(2+105*4**4)
    ob=defaultdict(list)
    fixed=read('a_tri/planes')
    for i,p,w in rows(J):
        if p!=fixed[str(i)][0]:continue
        y=fixed[str(i)][1]
        v=j.moment(i,p,w,y)
        ob[i].append((v,p))
    assert sorted(ob)==list(range(1,11))
    err=sum(min(x)[0] for x in ob.values())+dev
    return dict(center=[j.lower(center),j.upper(center)],orbits=ng,groups=len(R),
        rms=j.upper(j.root(F(sum(R.values()),T))),
        by_rank={i:j.upper(min(row)[0]) for i,row in sorted(ob.items())},
        by_degree={str(k):j.upper(j.root(F(v,T))) for k,v in sorted(byz.items())},
        err=j.upper(err),lower=j.lower(center-err),upper=j.upper(center+err))
if __name__=='__main__':print(json.dumps(run(),indent=1))
