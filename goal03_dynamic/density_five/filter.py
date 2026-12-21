"""Merge split roots at the terminal polynomial, before estimating the Markov remainder."""
from time5 import *
from math import ceil
N=32
S=10**28
@cache
def Bpow(b,n):
    assert abs(b)<=2*D and 0<=n<=3
    p=[F()]*n+[F(1)]
    for u in range(1,N-n+1):p.append(p[-1]*F(b,D*u))
    eps=8*F(abs(b)**(N-n+1),D**(N-n+1)*factorial(N-n+1))
    a=[sum(p[u]*F(comb(j,u),comb(N,u))for u in range(j+1))for j in range(N+1)]
    return [int(x*10**42//1)for x in a],eps+F(1,10**42)
def approx(row):
    a=[0]*(N+1)
    e=F()
    for (t,b,n),x in row.items():
        if not x:continue
        w,fee=Bpow(b,n)
        c=g.down(x)*g.exp0(t)
        for j,y in enumerate(w):a[j]+=y*c
        e+=abs(x)*fee+9*(2*abs(x)+2)/g.scale
    out=[z*S//(g.scale**2*10**42)for z in a]
    return out,ceil(e*S)+1
def shape(label):
    i,=[q(x) for x,j in label if j==-2]
    early=tuple(sorted((q(x),j) for x,j in label if j>=0))
    return i,early
def packet():
    _,_,lag=endpoint()
    _,out,n=push(lag)
    H=defaultdict(dict)
    degree=Counter()
    count=0
    for (kind,l,label),channels in out.items():
        i,s=shape(label)
        k=q(leg(label))
        ident=(i,s,l)
        assert (kind=='lag')==all(not t for _,t in s)
        assert len({t for _,t in s if t})<=1
        for (d,j,b),row in channels.items():
            if not row:continue
            key=(k,d,j,b)
            assert key not in H[ident]
            H[ident][key]=approx(row)
            count+=1
            degree.update(r for t,x,r in row)
    return dict(grid=S,degree=N,count=count,tests=n,monomials=sorted(degree.items()),
       max_error_units=max(v[-1]for row in H.values()for v in row.values()),
       pieces=[[t,[[k,*v]for k,v in sorted(row.items())]]for t,row in sorted(H.items())])
if __name__=='__main__':print(json.dumps(packet(),separators=(',',':')))
