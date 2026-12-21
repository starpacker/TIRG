"""Independent post-contraction histories. Use just the surviving mode and a possible visible stop."""
from orders import *
from decimal import Decimal as R,getcontext
import numpy as np
getcontext().prec=60
m=2974
@cache
def pre(x):return (R(x)/D).exp()
def pack():
    H=defaultdict(Counter)
    for T,w in e.g.weights().items():
        for p in range(max(T)):
            A=[u for u in range(4) if T[u]>p]
            a=-sum(q(legs[u])*(T[u]-p) for u in A)
            b=sum(q(legs[u]) for u in A)
            for i in A:
                for l in A:
                    if i==l:continue
                    y=tuple((k,min(p+1,T[j]))for j,k in enumerate(legs) if j not in (i,l))
                    tag=legs[i],legs[l],p,y
                    for (x,z),u in terms(T,p,i,l)[0].items():
                        H[tag][x+a,z+b,0]+=u*w
    return H
def polynomial(P):
    tab=Counter()
    for (x,y,r),v in P.items():
        tab[y,r]+=R(v.numerator)*pre(x)/R(v.denominator)
    # Form local Taylor coefficients in 60-digit arithmetic so the time
    # quadrature does not subtract exponentially larger point values.
    coeff=[R(0)]*40
    for (y,r),c in tab.items():
        assert abs(y)<=2*D
        v=c
        for n in range(40-r):
            coeff[n+r]+=v
            v*=R(y)/(D*(n+1))
    return list(map(float,coeff))
def val(P,z):return np.polynomial.polynomial.polyval(z,P)
def verify():
    z,wt=np.polynomial.legendre.leggauss(12)
    z=(z+1)/2
    wt=wt/2
    endpoint=Counter()
    base=Counter()
    dyn=Counter()
    W=[0.,.25,.5,.75,1.]
    for (k,b,p,nodes),row in pack().items():
        P=polynomial(row)
        x=p+z
        endpoint[q(k),q(b)]+=np.dot(val(P,z)*wt,np.exp(-sum(q(a)*(x-r) for a,r in nodes if r<=p)/D))
        for idx,(a,r0)in enumerate(nodes):
            # Choose a MARK before coalescing coincident visible slots.
            if r0>p:continue
            c,r=nodes[1-idx]
            delta=m+q(b)+q(plus(k,b))-q(k)
            for l in range(r0,p+1):
                rev0=sum(q(v)*(l-s)for v,s in nodes if s<=l)
                rev1=sum(q(v)for v,s in nodes if s<=l)
                cell=p-l
                mid=l<r<=p
                for j in range(cell+1):
                    for o,w in enumerate(W):
                        # Build quadrature on the original v=y-l,u=x-p square
                        # keeping the inserted observation t fixed.
                        if not mid:
                            tag=q(c),-1 if r>p else 0
                            intervals=[(0.,1.)]
                            if j==cell:intervals=[(w,1.)]
                            if j==cell-1:intervals=[(0.,w),(w,1.)]
                        elif j<r-l:
                            tag=q(c),-1
                            intervals=[(0.,1.)]
                        else:
                            tag=q(c),r-l
                            intervals=[(w if j==cell else 0.,1.)]
                        for lo,hi in intervals:
                            if hi==lo:continue
                            u=(lo+(hi-lo)*z)[:,None]
                            x=p+u
                            split=mid and j>=r-l
                            if not mid:cap=np.minimum(1.,cell+u-j-w)
                            elif split:cap=1.
                            else:cap=min(1.,r-l-j-w)
                            v=cap*z[None,:]
                            t=l+j+w+(0. if split else v)
                            E=(rev0+rev1*v)
                            if r>p:E=E+q(c)*(x-t)
                            if mid and not split:E=E+q(c)*(r-t)
                            coeff=val(P,u)*cap*(hi-lo)*wt[:,None]*wt[None,:]/62500.
                            for n in (1,3,5):
                                # Use the single surviving momentum k+b, no
                                # formal split left and no minus-2q subtraction.
                                fee=np.sum(coeff*np.exp(-(E+(q(plus(k,b))+m*n)*(x-t))/D))
                                key=q(k),q(a),delta,n,q(b)
                                dyn[key,tag,j,o]+=fee
                                if not j and not o:base[key]+=250*fee
    _,C,S,H,_=e.full()
    assert set(C)==set(endpoint) and set(S)==set(base)
    err=0.
    count=0
    for (_,j,label),rows in H.items():
        i,=[q(v)for v,r in label if r==-2]
        for (k,d,n,b),row in rows.items():
            tag=Counter((q(v),r)for v,r in label if r>=-1)
            tag[b,-1]-=1
            key,=list(tag.elements())
            poly=polynomial(row)
            for o,w in enumerate(W):
                target=(k,i,d,n,b),key,j,o
                assert target in dyn or w==1
                ref=dyn.pop(target,0.)
                err=max(err,abs(val(poly,w)-ref))
                count+=1
    assert not dyn
    def compare(w0,r0):
        return max(abs(w0[k]-float(e.enclose(v)[0])) for k,v in r0.items())
    raw=compare(endpoint,C)
    last=compare(base,S)
    assert max(raw,last,err)<2e-16
    return dict(endpoints=len(C),static=len(S),histories=count,endpoint_abs=float(raw),static_abs=float(last),dynamic_abs=float(err))
if __name__=='__main__':print(json.dumps(verify(),indent=1))
