"""Joint T4 zero-mode and parity envelopes. The pole inputs use 48/64."""
from single import R,sqrt,iv,F,W,M,zero
from math import comb
from functools import lru_cache
from goal03r3.orthogonal.stop import support as H
from window_action import prices,hyper,rr,fourth,elapsed
assert H.prices is prices
assert M[zero]<R('.395551')
m2,m4,m6,m8=map(R,('.037867','.006400','.004260','.00587'))
lo=R('.026732')
z=R(['.03137','.03138'])
d=R('.9')/64
D=d*16
delta=R('.001375')
f=R('.564')
@lru_cache(None)
def occupation():
    m=1,m2,m4,m6,m8
    def moment(i,j):
        return sum(comb(i,k)*(1-lo/2)**(i-k)*m[j+k]/(2**k) for k in range(i+1))
    poly=moment(4,0),moment(2,1),m4
    # e0 = 1 + (u² - E u²)/2. For stop/ the subtracted constant is larger.
    rows,_=prices()
    costs=[]
    for (x,q),(y,v) in zip(rows,rows[1:]):
        costs.append(sqrt(rr(y-x)*fourth(rr(y),poly)*rr(q-v)))
    costs[-1]+=costs[-1]*rr(rows[-1][1]/(2*(rows[-2][1]-rows[-1][1])))
    C,S=hyper(d)
    early=[(C-1)*sqrt(fourth(i*d,poly,False))+S*sqrt(max(R(0),fourth(i*d,poly).b)) for i in range(16)]
    vis=elapsed(0)
    table={}
    tail=R(0)
    best=(R(2),)
    for (x,q),cost in reversed(list(zip(rows,costs))):
        tail+=cost
        t=rr(x)
        c,s=hyper(t)
        cut=(C-1)*sqrt(fourth(t,poly,False))+S*sqrt(fourth(t,poly))
        first=vis/d*sum(min(u.b,cut.b) for u in early)
        best=min(best,((first+2*f*tail).b,x))
        table[x]=(c,s,sqrt(2*tail).b)
    return table,sqrt(best[0]).b,best[1]

def deviations(N,n=128):
    # With the true z and v, a_e=1+(u²−v)/2 and a_o=u.
    a=1-z/2
    q=delta+sqrt(a**2*(m4-lo**2)/4+a*(m6-lo**3)/24+(m8-lo**4)/576)
    u=sqrt(a**2*m2+a*m4/3+m6/36)
    de=delta+sqrt((z/4)**2*(m4-lo**2)+(m8-lo**4)/576)
    do=sqrt(m6/36+z**2*m2/4-z*lo**2/6)
    for i in range(n):
        ne=N*(i+1)/n
        no=N*sqrt(1-(R(i)/n)**2)
        yield q+ne,u+no,de+ne,do+no
def support(N,verbose=False):
    assert H.verify()
    T=occupation()[0]
    u,v,s=T[F('.043')]
    U,V=hyper(D)
    y=R('.6')
    A=u+1/(4*H.a)+(1+1/y)*(U-u)
    B=v+1/(4*H.b)+(1+1/y)*(V-v)
    harm=max((A*de**2+B*do**2).b for _,_,de,do in deviations(N,512))
    regular=sum(x*r for x,r in zip((R(1),m2,m4,m6),H.coeff))
    def offset(x):
        return H.L0*(H.c-x)/2+A*((H.c-x)/2)**2+H.coeff[1]*(x-m2)
    shift=max(offset(lo).b,offset(m2).b)
    price=sqrt(regular+shift+(1+y)*s**2+harm)
    if verbose:print('hinge regular, offset, late, errors, result',*[float(t.b) for t in (regular,shift,(1+y)*s**2,harm,price)])
    return price.b

def frontier(N,verbose=False):
    T,early,split=occupation()
    C,S=hyper(D)
    out=[]
    # The first pass chooses several trial cuts. Each line is certified separately.
    cuts=[x for x in T if F('.037')<=x<=F('.054') and x*1000==int(x*1000)]
    assert len(cuts)>8
    for q,u,de,do in deviations(N):
        post=(early+sqrt(f*((C-1)*de**2+S*do**2))).b
        best=(R(1),)
        for x in cuts:
            c,s,v=T[x]
            full=c*(1+q*q)-1+s*u*u+(v+sqrt((C-c)*de**2+(S-s)*do**2))**2
            best=min(best,(full.b,x))
        out.append((q.b,sqrt(best[0]).b,post))
    if verbose:
        print('N, cuts, visible split',float(N.b),len(cuts),float(split))
        print('individual maxima q r rho',*[float(max(k)) for k in zip(*out)])
    return out
if __name__=='__main__':
    import sys
    e,o=map(F,sys.argv[1:])
    iv.dps=44
    N=W.M.C.n48(e,o,False)
    frontier(N,True)
    support(N,True)
    W.M.rebase.guard()
