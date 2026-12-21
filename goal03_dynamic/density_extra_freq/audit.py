"""All negative-frequency adjoint coefficients via the identity R=(L*1)g -2Hg-Lg."""
from project import *
from itertools import combinations
from math import prod
from functools import cache
from collections import Counter
def verify(space):
    h,g,l,a,w=r.low()
    c=r.c
    one=list(raw1())
    G={u:y for u,y in g.items()}
    V={u:v*F(prod(c.q[j]for j in u),500**len(u))for u,v in zip(h,one) if len(u)<=4}
    @cache
    def canon(H):return c.canon(H)
    def transpose(H):
        # Ordered labelled partitions. The one-pair product exists only at n=6.
        n=len(H);y=F()
        for p in range(n-4,5):
            for ind in combinations(range(n),p):
                A=bytes(H[i]for i in ind)
                B=bytes(t for i,t in enumerate(H)if i not in ind)
                m=sum(c.w[i]for i in A)
                if not m:y+=V[canon(A)]*G[canon(B)]
                if n==6 and p==3 and m in c.ix:
                    i=c.ix[m]
                    y+=(1+V[canon(A+bytes([122-i]))]*F(500,c.q[i]))*G[canon(B+bytes([i]))]
        return y/T
    tab={r.encoded(u).ljust(16,b'\0'):(x,t,u)for u,x,t in zip(h,l,w)}
    @cache
    def normalized(key):
        nonlocal gap
        H=bytes(sorted(bytes([61])*key[0]+bytes(i-1 for i in key[1:]if i)))
        n=len(H)
        assert n and c.rate(H)<72000
        if n>8:return 0
        stats[n]+=1
        if n<=5:
            v,wt,u=tab[key]
            assert u==H
        else:
            v0=transpose(H)
            error=abs(F(api.probe(H,n),T)-v0)
            assert error<=F(200,T)
            gap=max(gap,error)
            w0=F(500**n,prod(c.q[i]for i in H))
            v=v0*w0
            wt=w0*c.mul(H)/c.orbit(H)
            sums[n,(c.rate(H)-1487*n)//4500]+=v*v/wt
        d=F(c.rate(H),500)-144
        return (1 if v<0 else -1)*r.isqrt((T*T*v*v/(-d*wt))//1)
    stats=Counter();sums=Counter();gap=F()
    totals=[0]*7959;eps=[0]*7959
    vals,_=r.small(h,l,a,w)
    with r.native('witness.c')as api:
        r.setup(api,h,g,vals)
        api.probe.argtypes=[ct.c_void_p,ct.c_int]
        api.probe.restype=ct.c_int64
        for i in range(128):
            tab2=np.fromfile(space/f'p{i}',dtype=[('key','16u1'),('i','i8'),('v','i8')])
            for key,j,x in struct.iter_unpack('<16sqq',tab2[tab2['i']>0].tobytes()):
                z=normalized(key)
                totals[j-1]+=x*z
                eps[j-1]+=abs(x)+abs(z)+1
    assert stats=={1:1,2:7,3:30,4:144,5:401,6:917,7:563,8:712}
    fixed=r.read('density_adjoint4/fixed')
    for n in [6,7,8]:
        for j,lo,hi in fixed['hist'][str(n)]:
            if 1487*n+4500*j<72000:
                assert lo<=sums[n,j]*T*T<=hi
                del sums[n,j]
    assert not any(sums.values())
    obs=json.loads((place/'forms.json').read_bytes())
    assert all(abs(u-v)<=x+y for u,v,x,y in zip(totals,obs['rhs'][2],eps,obs['width'][2]))
    return dict(rows={str(n):stats[n]for n in range(1,9)},joint_entries=7959,max_grid_error=r.up(gap*T),allowed=200)
if __name__=='__main__':
    z=verify(Path(sys.argv[1]))
    path=place/'audit.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(z,f,indent=1);f.write('\n')
    else:assert z==json.loads(path.read_bytes())
    print(z)
