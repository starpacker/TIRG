"""Shared-shell support for weighted forward drift times zero, one or two observed modes."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'joint_modes'))
import directions as D
from directions import cache,F,P,ceil,prod,defaultdict,one,ru,out,json,ranks,R
from itertools import product
from collections import Counter
from math import comb
sys.path.insert(0,str(here.parent/'pair_force'))
import measure as m
import one as o
import weighted_force as w
assert __debug__ and Path(m.__file__).resolve().parent==here.parent/'pair_force'
K=D.K+(81,)
keys=('a','d','c')
assert tuple(m.K[k] for k in keys)==D.K
@cache
def cost(p):
    def col(k,x):
        return tuple((a+b*k*x if a and b else (a+b*k)*x**j) for a,b,j in D.caps(p))
    return [col(k,x) for k in K for x in D.grid[:-1]]

@cache
def orientation(mult,q):
    M=sum(mult)
    if not M:return F(1)
    support=[k for k,i in zip(m.K,mult) if i]
    v=F(1)
    for j in range(1,1<<len(support)):
        keep=tuple(k for i,k in enumerate(support) if (j>>i)&1)
        a=min([q]+[F(i,2) for k,i in zip(m.K,mult) if k in keep])
        v=min(v,P(F(1,m.counts(keep)),a))
    return v*P(F(1,2),F(M,2))

@cache
def moment(A,B,r,mult,c):
    M=sum(mult)
    if not A+B:
        assert not c and not M
        return F(1),{}
    q=F(A+B,r)
    h,g=B/(2*q),A/(2*q)
    assert 0<=c<=1 and M<=B
    u=P(R[r],q)*orientation(mult,q)
    d={}
    eta=min(1-c,M/(2*q))
    if 1-c-eta:d[r,-1,h,g]=(1-c-eta)*q
    if c:d[r,-2,h,g]=c*q
    for k,i in zip(m.K,mult):
        if not i:continue
        t=F(i,M)
        u*=P(t,t*(F(M,2)-eta*q))
        if eta:d[r,keys.index(k),h,g]=eta*q*t
    assert sum(d.values())==q and min(d.values())>0
    return u,d

def sector(p,j,f,g,l,i,v,mw,gp,spec,chosen=None):
    a,b,random=f
    mult=list(mw)
    if b==1 and not random:
        mult[list(m.K).index(j)]+=p
        b=0
    M=sum(mult)
    A=i+p*a
    B=v+p*b+M
    index=0
    for r in ranks:
        if r<A+B:continue
        q=F(A+B,r)
        e=min(F(M),2*q)
        for t in ([e,F()] if e and b else [e]):
            theta=(2*q-t)/p if b else F()
            c=p*theta/(2*q) if q else F()
            if chosen is not None and chosen!=index and q<1:
                # Reconstruct labels without paying for unused Gaussian diagrams.
                # The sector selected by the certificate is always recomputed.
                if random and any(gp) and (1-q)*(12 if p==2 else 8)<1:
                    continue
                yield F(),moment(A,B,r,tuple(mult),c)[1]
                index+=1
                continue
            if p==2:y=m.gx(m.K[j],f,theta,g,l,1-q,gp)
            elif p==3:y=o.gaussian(m.K[j],f,theta,g,l,1-q,spec,sum(gp))
            else:
                assert p==4 and not any(gp)
                kind='single' if random else 'D'
                y=w.gauss(m.K[j],kind,f,theta,g,l,1-q,p)
                if y is not None:
                    if f[1]==1 and not random:y*=w.upstream.sized[m.K[j]]**2
                    if random:
                        z=w.gauss(m.K[j],'D',f,theta,g,l,1-q,p)
                        if z is not None:y=min(y,z*w.upstream.sized[m.K[j]]/2)
            if y is not None:
                u,d=moment(A,B,r,tuple(mult),c)
                assert u>0 and y>0
                yield ru(y*u),d
                index+=1
        if not A+B:break

@cache
def problem(name,choices=None):
    # p=2: reverse label followed by forward, p=3: forward then field, p=4: forward.
    p=int(name[0])
    pair=name[1:-1]
    n=int(name[-1])
    if p==2:
        assert pair in m.seq and n in (0,1,2)
        j=pair[1]
        rem=m.remaining(pair)
    elif p==3:
        assert pair in m.seq and n in (0,1)
        j=pair[0]
        rem=pair[1]
    else:
        assert p==4 and len(pair)==1 and pair in keys and n in (0,1)
        j=pair
        rem=''
    full=tuple(p*Counter(rem)[k] for k in m.K)
    terms=[]
    for g,l,i,v,coef in m.Uterms(n):
        for mw in product(*(range(z+1) for z in full)):
            gp=tuple(a-b for a,b in zip(full,mw))
            c=coef*prod(comb(a,b) for a,b in zip(full,mw))
            row=[list(sector(p,j,f,g,l,i,v,mw,gp,rem,
                      None if choices is None else choices[len(terms)][ix]))
                 for ix,f in enumerate(m.keys(j))]
            assert all(row)
            terms.append((c,row))
    return p,terms

def labels(terms):
    return sorted({z for c,row in terms for arr in row for u,d in arr for z in d})

def check(name,anchor,full=False):
    choices=tuple(map(tuple,anchor['choices']))
    p,terms=problem(name,None if full else choices)
    feat=labels(terms)
    theta=dict(zip(feat,map(F,anchor['theta']),strict=True))
    assert min(theta.values())>0
    coeff=defaultdict(F)
    constant=F()
    for (c,row),idx in zip(terms,anchor['choices'],strict=True):
        vals=[]
        for arr,j in zip(row,idx,strict=True):
            u,d=arr[j]
            assert u>0 and 0<=j<len(arr)
            val=ru(u*prod(P(theta[z],a) for z,a in d.items()))
            vals.append((val,d,ru(P(val,F(1,p)))))
        total=sum(v for _,_,v in vals)
        for val,d,v in vals:
            k=ru(c*val*(total/v)**(p-1))
            constant+=k*(1-sum(d.values()))
            for z,a in d.items():coeff[z]+=k*a/theta[z]
    fees=constant
    rows={}
    for r in ranks:
        prices=[F(x) for x in anchor['dual'][str(r)]]
        assert len(prices)==len(D.caps(r)) and min(prices)>=0
        active=[(i,q) for i,q in enumerate(prices) if q]
        values=[0]*(len(K)*D.M)
        for (s,l,h,g),v in coeff.items():
            if s!=r:continue
            b=D.box(h,g)
            a=ceil(one*v)
            for j in (range(len(K)) if l<0 else [l]):
                k=a*(K[j] if l==-2 else 1)
                for z,t in enumerate(b):values[j*D.M+z]+=k*t
        err=max([0]+[F(z,one**2)-sum(v[j]*c for j,c in active) for z,v in zip(values,cost(r),strict=True)])
        fees+=sum(prices)+err
        rows[r]=dict(dual=out(sum(prices)),slack=out(err))
    return dict(upper=out(fees),intercept=out(constant),by_p=rows)

if __name__=='__main__':
    cases=json.loads((here/'force_anchors.json').read_text())
    print(json.dumps({k:check(k,a,'--full' in sys.argv) for k,a in cases.items()},indent=1))
