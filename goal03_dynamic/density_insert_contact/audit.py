"""Exact contact identity on a small algebra, then full-sphere norm checks."""
from blocks import *
from itertools import combinations
Q=F
S=tuple(sorted(set((*f.root,*(z.neg(x)for x in f.root),z.zero,(0,1,0),(0,-1,0)))))
def inv(x):return Q(1000,z.q(x))
bias1=Q('1.974')-Q('.824')**2/2-sum(inv(k)for k in f.ms)/2
bias0=-Q('.824')-Q('.824')**3/6+sum((Q('.18')*z.dot(k,k)-Q('.412'))*inv(k)for k in f.ms)
def coeff(D):
    if len(D)==3:return -Q(1,6)
    if len(D)==2:return -Q(206+90*z.dot(*D),500)
    return bias1 if D else bias0
def remove(w,j):
    return w[:j]+w[j+1:]
def ordered(Domain,r,t):
    if not r:
        if t==z.zero:yield ()
    else:
        for R in product(Domain,repeat=r-1):
            p=z.total(R) if R else z.zero
            x=tuple(a-b for a,b in zip(t,p))
            if x in Domain:yield (*R,x)
def unit(k):return Counter({k:Q(1)})
def scaleadd(x,y,a):
    for k,v in y.items():x[k]+=a*v
def raising(data,b,weight,flag=None):
    y=Counter()
    for H,a in data.items():
        if flag is not False:y[canon((*H,b))]+=weight*a
        u=z.neg(b)
        if flag is not True and u in H:y[remove(H,H.index(u))]+=a*H.count(u)*inv(b)
    return y
def wickproduct(H,R):
    if not R:
        yield H,Q(1)
        return
    k=R[0];v=z.neg(k)
    for J,c in wickproduct(H,R[1:]):yield canon((*J,k)),c
    if v in H:
        scale=H.count(v)*inv(k)
        for J,c in wickproduct(remove(H,H.index(v)),R[1:]):yield J,c*scale
def apply(j,v,B,domain):
    y=Counter()
    for r in range(4-len(B)):
        f0=Q(factorial(r+len(B)),factorial(r))*prod(inv(b)for b in B)
        target=z.total((j,*B))
        for t in ordered(domain,r,target):
            k=f0*coeff(tuple(z.neg(b)for b in B)+t)
            for H,w in v.items():
                for U,m in wickproduct(H,t):y[U]+=w*k*m
    return y
def test_small():
    cases=0;count=0
    for E in groups():
        if len(E)<2:continue
        for mark in range(len(E)):
            rest=remove(E,mark)
            zs=[Q(5+i,4)for i in range(len(rest))]
            for j in (z.zero,*S[::2]):
                # Repeated and competing partners in the derivative input.
                v=unit(canon((z.neg(rest[0]),z.neg(rest[-1]),z.zero)))
                direct=apply(j,v,(),S)
                for b,z0 in zip(rest,zs):direct=raising(direct,b,z0)
                for mask in range(1<<len(rest)):
                    arr=v;B=[];a=Q(1)
                    for l,(b,z0)in enumerate(zip(rest,zs)):
                        if mask>>l&1:B.append(b);a*=1-z0
                        else:arr=raising(arr,b,z0)
                    scaleadd(direct,apply(j,arr,tuple(B),S),-a)
                assert all(x==0 for x in direct.values())
                cases+=1;count+=len(direct)
    return cases,count
def trial(api,E,i,b,r,m,H):
    emitted=Counter()
    for k,j in enumerate(H):
        data=unit(remove(H,k))
        if r:data=raising(data,r[0],1,m)
        scaleadd(emitted,apply(j,data,b,f.ms),1)
    assert all(z.total((i,*T))==z.zero for T in emitted)
    y=np.zeros((8,6))
    for T,a in emitted.items():
        d=len(T)
        cost=prod(factorial(v)*inv(x)**v for x,v in Counter(T).items())*a*a
        lam=sum(f.q(k)for k in T)
        # Linear polynomial of the true output frequency.
        p=1+.2*(lam/294-1)
        y[d]+=float(cost)*np.array([1,1,1,p*p,p*p/lam,p*p*lam])
    data=np.zeros(1,dtype=hdtype)
    data['n']=len(H)
    data['h'][0,:len(H)]=[idx[x]for x in H]
    co=np.zeros(order+4)
    co[:5]=[1,1,1,1,.2]
    co*=sqrt(f.nu(H))
    total=np.zeros((6,8,9))
    rs=idx[r[0]]if r else -1
    p=sum(int(mom[idx[k]])for k in b)
    code0=api.batch(data.ctypes.data,1,co.ctypes.data,idx[i],p,rs,int(m),
                    3-len(b),kernel(b).ctypes.data,total.ctypes.data)
    assert not code0,code0
    upper=assess(total,0.)[:,:6]
    actual=np.sqrt(y)
    assert np.all(upper+1e-13>=actual)
    return np.max(actual/(upper+1e-30)),len(emitted)
def test_full():
    n=0;ratio=0;outputs=0
    with setup()as api:
        for E in groups():
            if len(E)<2:continue
            for j,i in enumerate(E):
                rest=remove(E,j)
                for _,mask,B,r in choices(rest):
                    H=tuple(z.neg(x)for x in E)
                    for v in (H,(*H,z.zero,z.zero)):
                        a,b=trial(api,E,i,B,r,bool(mask),canon(v))
                        ratio=max(ratio,a);outputs+=b;n+=1
    return dict(cases=n,outputs=outputs,max_ratio=float(ratio))
if __name__=='__main__':
    n,k=test_small()
    x=dict(cases=n,identities=k,full=test_full())
    print(x)
    path=folder/'test.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(x,f,indent=1);f.write('\n')
    elif path.exists():
        old=json.loads(path.read_bytes())
        assert x['cases']==old['cases']and x['identities']==old['identities']
        np.testing.assert_allclose(list(x['full'].values()),list(old['full'].values()),rtol=1e-8)
