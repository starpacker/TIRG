"""Conditional angular-binomial test. Integer normal rectangles, exact survival integration."""
from angular import *
from fractions import Fraction as F
from functools import lru_cache
from math import comb,ceil
from mpmath import iv
sys.path.insert(0,str(r3/'pupil/audit'))
import symmetric
R=iv.mpf
iv.dps=49
S=10**96
P=10**15
D=256
G=4096
ell=22
def rr(x):return R(x.numerator)/x.denominator
def order():
    # Each candidate certificate is checked by the exact finite binomial left tail.
    n=1<<23
    from scipy.special import betainccinv
    assert 7*32*8*3*272*iv.exp(-ell)<R('.000409')
    assert all(k in [2**i for i in range(7)] and j in range(1,33) for k,j in options)
    out=[]
    for k in L.ranks:
        p=F(ceil(betainccinv(k,n+1-k,np.exp(-ell))*10**15)+7,10**15)
        q=rr(p)
        a=(1-q)**n
        total=a
        for j in range(1,k):
            a=a*(n+1-j)/j*q/(1-q)
            total+=a
        assert total<iv.exp(-ell)
        out.append(p)
    return out
@lru_cache(None)
def normal():
    """Bounds to Phi(-i/G) in integer units 1/S. Include the nonzero tail after 16."""
    b=F(1,2*G**2)
    # Densities at 0,1/G,...,16. bracketing exp(-b) and its powers.
    q0=(1-b)*S
    q1=(1-b+b*b/2)*S
    a0=int(q0);a1=ceil(q1)
    g0=int(S*F('.3989422804014326779399460599343818684758'))
    g1=int(S*F('.3989422804014326779399460599343818684760'))+1
    # Only 49 digits are requested. Integer bounds checked explicitly.
    assert R(g0)/S<1/iv.sqrt(2*iv.pi)<R(g1)/S
    n=16*G
    l=[g0];u=[g1]
    dl=a0;du=a1
    l2=a0*a0//S
    u2=(a1*a1+S-1)//S
    for j in range(n):
        g0=g0*dl//S
        g1=(g1*du+S-1)//S
        dl=dl*l2//S
        du=(du*u2+S-1)//S
        l.append(g0);u.append(g1)
    lo=[0]*(n+1);hi=[0]*(n+1)
    low=0;high=(u[-1]*G+15)//16
    hi[-1]=(high+G-1)//G
    for j in range(n-1,-1,-1):
        low+=l[j+1];high+=u[j]
        lo[j]=low//G;hi[j]=(high+G-1)//G
    assert lo[0]*2<S<hi[0]*2
    return lo,hi
def lowexp(x):
    """Lower integer to P exp(-x) via a small-argument cubic and repeated squaring."""
    k=1<<16
    y=x/k
    assert 0<=y<=F(1,1000)
    u=1-y+y*y/2-y**3/6
    a=(u*10**32).__floor__()
    for j in range(16):a=a*a//10**32
    return a*P//10**32
@lru_cache(None)
def primary(a):
    return [lowexp((a*i/D)**2) for i in range(D+1)]
@lru_cache(None)
def repeat(k,j):
    a=F(j,8)*F('1.000000000001')
    out=[]
    for v in primary(a):
        H=P**64-sum(comb(64,r)*v**r*(P-v)**(64-r) for r in range(k))
        out.append(H//P**63)
    return out
def single(t,s,opt,prices):
    k,j=opt
    sprime=F(float(8.*float(t)/j))
    assert t/sprime<=F(j,8)*F('1.000000000001')
    lo,hi=normal()
    a=primary(t/s)
    h=repeat(k,j)
    g=[x*y//P for x,y in zip(a,h)]
    assert g[0]==P and min(g)>=0
    w=[x-y for x,y in zip(g,g[1:]+[0])]
    assert min(w)>=0
    # Original even-set perimeter bound, applied at a starting quantile in [-10,-2].
    speed=F(1)+F(3,4)/258
    T=int(G*t*speed*10**12)
    offset=[i*T//(D*10**12) for i in range(D+1)]
    weights=[(j,d) for j,d in zip(w,offset) if j]
    out=[]
    for p in prices:
        def ok(v):
            if v<offset[-1]:return False
            return sum(j*lo[v-d] for j,d in weights)*p.denominator>p.numerator*S*P
        l=2*G;r=10*G+1
        if not ok(l):
            l=max(l,offset[-1])
            if not ok(l):out.append(1.);continue
        while r-l>1:
            m=(r+l)//2
            if ok(m):l=m
            else:r=m
        assert ok(l)
        z=F(hi[l],S)
        u=float(np.nextafter(float(z),np.inf))
        assert F(u)>=z
        out.append(u)
    return out
def probabilities(t,s,valid):
    p=order()
    d=np.ones((len(L.ranks),len(t),len(options)))
    for i in np.flatnonzero(valid):
        for j,opt in enumerate(options):
            d[:,i,j]=single(F(float(t[i])),F(float(s[i])),opt,p)
    return d
def raw():
    a=np.load(here/'angular.npz')
    top,idx,t,s,valid=sources()
    assert str(a['seed'])==str(seed) and np.array_equal(a['keys'],np.unique(idx[:,:,valid]))
    v=a['levels']
    assert v.shape==(8,3,len(t),16)
    assert np.all(np.isfinite(v)) and np.all(v<=top[-np.array(L.ranks),:,:,None]) and np.all(v>=top[0,:,:,None])
    print('sha virtual retests',str(a['sha']),len(a['keys']),flush=True)
    d=probabilities(t,s,valid)
    return v,d,valid
def old():
    rows=[]
    for n in (256,512):
        top,idx,t,s=L.checked(n)
        rows.append((str(n),top,symmetric.probs(n,t,s)))
        rows.append((str(n)+'x64',retest.ceiling(n,top,idx),symmetric.probs(n,t,s,True)))
    return rows
def compute():
    v,d,valid=raw()
    print('normal rectangle complete',flush=True)
    rows=old()
    import centers
    main=centers.bounds()
    out=[]
    for j in range(3):
        before=[(v,p,(tag,*m)) for tag,x,w in rows for v,p,m in L.schedule(x,w,j)]
        extra=[(F(v[r,j,k,q]),F(d[r,k,q]),('extra',r,k,q)) for r,k,q in zip(*np.where(d<1))]
        vals=[]
        for c in range(2*j,2*j+2):
            oldcost,_=L.integrate(before,j,L.caps[c])
            val,trace=L.integrate(before+extra,j,L.caps[c])
            assert val<=oldcost
            print(j,L.caps[c],float(main[c]),float(oldcost),float(val),float(main[c]+val),sum(i[0][0]=='extra' for i in trace),flush=True)
            vals.append(main[c]+val)
        out.append(min(vals))
    print('back before charge',*[float(x) for x in out],flush=True)
    return out
if __name__=='__main__':
    if sys.argv[1:]==['--check']:
        print('normal',normal()[0][5*G]/S,normal()[1][5*G]/S)
        print('cost',single(F('.9'),F('.7'),options[0],order()))
    else:
        import json
        ans=compute()
        print('receipt',json.dumps(list(map(str,ans))))
