"""Transport all odd uniform Wick orders of the fifth sector. Times measured in frames."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'five_signed'))
import transport as tr
from transport import *
assert tr.home==here.parent/'five_signed'
ms=F('2.974')
coeff={1:15/ms**2,3:10/ms,5:F(1)}
def integral(row):
    out=Counter()
    for (t,b,n),x in row.items():
        if not b:
            out[t]+=x/(n+1)
            continue
        u=F(D,b)
        c=x*u
        for s in range(n,-1,-1):
            out[t+b]+=c
            if not s:out[t]-=c
            c*=-u*s
    return out
def endpoint():
    # Restrict to x>=0 before reverse transfer. The pre-onset integral is
    # retained separately to allow comparisons with the old ledger.
    at=defaultdict(Counter)
    pre=defaultdict(Counter)
    raw=defaultdict(lambda:defaultdict(Counter))
    for t,w in g.weights().items():
        for j in range(-1,max(t)):
            for i,k in enumerate(legs):
                if t[i]<=j:continue
                B=tuple((legs[u],t[u] if t[u]<=j else -1)for u in g.slots if u!=i)
                label=canonical(B+((k,-3),))
                for d in {d for p,r,d in pairs(k)}:
                    row=g.cut(t,j,i,d,w)
                    if j>=0:
                        g.add(raw[d][j,label],row,2)
                        a,b=g.fee(label,j)[1]
                        g.add(at[q(k),d],row,2,a,b)
                    else:g.add(pre[q(k),d],row,2)
    lag=defaultdict(dict)
    for d,base in raw.items():
        for tag,row in g.parts(base).items():lag[tag][d]=row
    amid={}
    for k,row in at.items():
        amid[k]=integral({(t,b,0):v for (t,b),v in row.items() if v})
    return amid,{k:g.preparation(x) for k,x in pre.items()},lag
def leg(label):
    k,=[a for a,t in label if t==-3]
    return k
@cache
def hit(k,b):
    # If possible the contact is unique since the two split momenta differ.
    I=[d for p,r,d in pairs(k) if neg(b) in (p,r)]
    assert len(I)<=1
    return I[0] if I else None
@cache
def contacts(label):
    k=leg(label)
    return Counter((q(b),t,hit(k,b))for b,t in label if t>=-1 and hit(k,b)!=None)
def freq(label,d,j):
    return rate(label,d)+(j-5)*2974
def push(lag):
    # A split monomial is plain at x and becomes Wick at t. For the
    # short channel subtract 2q_b from the rate only while b is moving.
    # The channel already includes the multiplicity of the possible contacts,
    # but the Gaussian covariance 1/q_b is supplied at the consumer.
    raw=defaultdict(lambda:defaultdict(Counter))
    st=defaultdict(Counter)
    checks=defaultdict(Counter)
    for (kind,k,label),channels in lag.items():
        a,i=modes(label)
        R0=R(label)
        mid=[(q(b),l)for b,l in label if l>0]
        ell=min((l for v,l in mid),default=0)
        assert (kind=='middle')==bool(mid) and all(r==ell for _,r in mid)
        for d,row in channels.items():
            if mid:bare=unweight(row,R0)
            original=integral(row)
            slices=[(0,0,1)]+[(qq,t,m)for (qq,t,z),m in contacts(label).items()if z==d]
            for j in coeff:
                lam=freq(label,d,j)
                for b,t,m in slices:
                    index=(a,i,d,j,b)
                    test=checks[index]
                    for u,x in original.items():test[u]-=m*x
                    nu=lam-(2*b if t==-1 else 0)
                    for p in range(k+1):
                        move=t==-1 or t>p
                        short=b if move else 0
                        v=nu+sum(q0 for q0,l in mid if l>p)
                        if t>p:v-=2*b
                        if p>=ell:
                            x=take(row,nu,-nu*(k-p),nu,p==k)
                            tag=(kind,p,cap(label,p))
                        else:
                            T=-nu*(k-p)-(v-nu)*(ell-p)
                            y=take(bare,nu,T,v,False)
                            x=Counter()
                            if R0==v:
                                merge(x,y,F(R0,D))
                                if p==ell-1:
                                    for (u,s,l),val in y.items():x[u,s,l+1]-=val*F(R0,D)
                            else:
                                u=F(R0,R0-v)
                                merge(x,y,u)
                                merge(x,y,-u,v-R0,(R0-v) if p==ell-1 else 0)
                            tag=('lag',p,cap(label,0))
                        assert v==freq(tag[2],d,j)-2*short
                        # For b fixed, later cells where b already stopped carry
                        # the plain channel. These cells only enter its check.
                        if not b or short:merge(raw[tag][d,j,short],x,h*m)
                        if p==0:
                            for (u,_,l),z in x.items():
                                if not l:
                                    st[index][u]+=m*z
                                    test[u]+=m*z
                        for u,z in integral(x).items():test[u]+=h*m*z*F(v,1000)
    assert all(not any(y.values()) for y in checks.values())
    trim=lambda r:{i:x for i,x in r.items() if x}
    return {k:trim(v) for k,v in st.items()},{k:{a:trim(x) for a,x in v.items()}for k,v in raw.items()},len(checks)
def run():
    at,pre,lag=endpoint()
    s,data,n=push(lag)
    # Cross check degree five against the unsplit transfer, for each ordinary history.
    s0,x0=collect(lag)
    assert set(data)==set(x0)
    for (k,i),tab in s0.items():
        for d,row in tab.items():assert not any(row[u]-s[k,i,d,5,0].get(u,0)for u in set(row)|set(s[k,i,d,5,0]))
    for tag,v in x0.items():
        for d,row in v.items():assert data[tag][d,5,0]==row
    def show(k):return ','.join(map(str,k))
    def units(w):return interval(tuple(t*10**6 for t in w))
    return dict(tests=n,histories=len(data),dynamic_rows=sum(map(len,data.values())),
        contact_rows=sum(int(bool(b))for v in data.values()for d,j,b in v),
        endpoint={show(k):units(enclose(x))for k,x in sorted(at.items())},
        preparation={show(k):units(x)for k,x in sorted(pre.items())},
        propagated={show(k):units(enclose(x))for k,x in sorted(s.items())})
if __name__=='__main__':print(json.dumps(run(),indent=1))
