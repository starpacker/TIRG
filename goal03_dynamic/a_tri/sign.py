"""A sign-averaged price of tensor jets, respecting the Fourier reality constraint."""
from check import *
from math import prod
from itertools import combinations
@cache
def sphere(k):
    x=(k+32)%64-32
    y=((k-x)//64+32)%64-32
    z=((k-x)//64-y)//64
    a,b,c=sorted((abs(x),abs(y),abs(z)))
    return a+32*b+1024*c
def code(k):return k[0]+64*k[1]+4096*k[2]
metrics={abs(code(k)):9*S.dot(k,k) for k in S.order}
q={k:500*r+1487 for k,r in metrics.items()}
@cache
def signed(T):
    if not T:return (0,)
    rest=signed(T[:-1])
    return tuple(x+y for x in rest for y in (T[-1],-T[-1]))
@cache
def signature(T):
    hist=tuple(sorted(sphere(x) for x in signed(T)))
    return tuple(sorted(metrics[x] for x in T)),hist
@cache
def subset(H):
    u=tuple(sorted(abs(k) for k in H))
    return u,sphere(sum(H)),prod(q[i] for i in u)
TQ=10**35
def groups(raw):
    C=defaultdict(Counter)
    for H,v in raw.items():
        if not v or not H:continue
        z=H.count(S.zero)
        P=tuple(code(k) for k in H if k!=S.zero)
        m=ceil(TQ*v*v*meta(H)[2])
        assert len(H)<=10 and len(P)<=7
        for b in range(len(P)+1):
            for L in combinations(P,b):
                u,l,e=subset(L)
                C[u][l,z,len(P)+z]+=e*m
    R=defaultdict(Counter)
    for u,buck in C.items():
        R[signature(u)].update(buck)
    J=defaultdict(Counter)
    for sig,B in R.items():
        shell,hist=sig
        b=len(shell);r=sum(shell)
        # Cache the degree before taking roots. Reserve common factorial and 500^j.
        for (l,z,n),v in B.items():
            for g in range(z+1):
                j=g+b
                if not 1<=j<=10:continue
                J[j,sig][l,n-j]+=v*comb(z,g)*1487**g
    return J
def reduce_jet(J):
    R=defaultdict(Counter)
    for (j,sig),vals in J.items():
        shell,hist=sig
        b=len(shell)
        r=sum(shell)
        for p in range(j+j%2,min(14,2*j)+1,2):
            if p<=j:continue
            # common denominator (p-j)^10 500^j j! TQ * 2^b
            P=Counter()
            for (l,d),v in vals.items():P[l]+=v*j**d*(p-j)**(10-d)
            w=sum((isqrt(v*hist.count(l)-1)+1) for l,v in P.items())
            R[j,p][b,r]+=w*w
    return {(j,p):{(b,r):F(v,(p-j)**10*500**j*fac(j)*TQ*2**b) for (b,r),v in d.items()}
        for (j,p),d in R.items()}
def evaluate(raw):
    sig=groups(raw)
    rows=reduce_jet(sig)
    costs={}
    for (j,p),w in rows.items():
        S0=F(A.inputs[str(p)]['s'])
        fac1=S0**(2*j-p)
        def price(index):
            a,b=supports(p)[index]
            return fac1*sum(v*(a*b)/(b+F(r,j)*a) for (_,r),v in w.items())
        aa=np.array([[float(x),float(y)] for x,y in supports(p)])
        u=np.array([float(v) for v in w.values()])
        z=np.array([r/j for b,r in w])
        k=int(np.argmin(np.sum(u/(1/aa[:,0:1]+z/aa[:,1:2]),axis=1)))
        x=root(price(k))
        costs[j]=min((x,p,k),costs.get(j,(10**6,)))
    return costs
def run():
    extend()
    w=json.loads((here/'more.json').read_bytes())
    base=unit*F(read('gram_tail/checked')['physical_partial_lower'])
    debit=F('1e-14')
    assert sum(1/x for x in S.q.values())<4 and F(A.inputs['8']['s'])<=1
    assert debit>7*F('1e-31')*unit*12*3**7*(2+105*4**4)
    ans={}
    for name,v in w.items():
        names=name.split('+')
        assert len(names)<=7 and all(F(bounds[u][1])-F(bounds[u][0])<=F('1e-31') for u in names)
        raw=assemble(names,v)
        C=evaluate(raw)
        assert max(C)==max(map(len,raw))
        err=sum(z[0] for z in C.values())+debit
        x=raw[()]
        ret=base+x-err
        ans[name]=dict(orbits=sum(bool(v) for v in raw.values()),center=[lower(x),upper(x)],
           ranks={k:[upper(r),p,i] for k,(r,p,i) in sorted(C.items())},error=upper(err),
           contribution=[lower(x-err),upper(x+err)],subtotal_lower=lower(ret))
        if '--progress' in sys.argv:print(name,float(err),float(ret),file=sys.stderr,flush=True)
    return dict(unit='1e-6',interval_debit=upper(debit),partial_before=lower(base),
                rows=ans,complete_sign=None,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
