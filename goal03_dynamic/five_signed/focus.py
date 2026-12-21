"""Physical drift and equal-time field costs for the signed transfer."""
from transport import *
from grouped import ph,zero,power,rounded,prod,block,product
assert __debug__
def root(x,n):return power(x,F(1,n))
def K(z):return F(q(z)-2974,1000)
def lift():
    a=g.a
    rec=ph.read('transverse_tilt/extended')['16']
    C=F(rec['HS'])**2+14*F(rec['op'])**2
    r=F('.00141911')
    s=rounded((r+root(r*r+4*C,2))/2)
    assert '16' not in a.inputs and s<1
    # The plane needs joint support, not merely two marginal estimates.
    # x+.66871*y <= M sqrt(x) <= .691^16, where x=E s^16,y=E s^14 T.
    top=ph.read('transverse_tilt/extended')['28']
    M=(F(top['HS'])**2+14*F(top['op'])**2)*F(a.inputs['14']['s'])**6+r*F(a.inputs['14']['s'])**7
    assert M**2<F('.691')**16<min(s**16,F('.66871')*F(rec['steps']['1']['gradient']))
    a.inputs['16']=dict(s=str(s),steps=rec['steps'])
    a.planes['16']=[(None,None,None,s**16,F(rec['steps']['1']['gradient']))]
    return s

@cache
def dplus(k):
    x=ph.read('paired_caps/moments')
    return root(F(x['4'+{11974:'a',20974:'d',47974:'c'}[k]+'0']['upper']),4)
@cache
def dminus(k):return ph.force()[k]
@cache
def obs(k,*marks):
    rest=list(legs)
    for i in [k,*marks]:rest.remove(next(x for x in rest if q(x)==i))
    return tuple(rest)
def basis(k):return next(x for x in legs if q(x)==k)
def by_mark(k,i):
    term=obs(k,i)
    split=basis(k)
    m=basis(i)
    pair=tuple((r if p==neg(m) else p,d) for p,r,d in pairs(split) if neg(m) in (p,r))
    assert len(pair)<=1
    return g.normal(split,term),pair,term
def project(a,s):
    ret={}
    for label,channels in a.items():
        k,=[q(x) for x,t in label if t==-3]
        c=sum(g.bound_group(*g.normal(basis(k),obs(k)),10,True))
        price={}
        rows={i:{d:enclose(v) for d,v in row.items()} for (sp,i),row in s.items() if sp==k}
        assert len(obs(k))==3
        for keep in product([False,True],repeat=len(rows)):
            z=Counter()
            choices=[i for i,y in zip(rows,keep) if y]
            coeff=max(absmax(addall([cc]+[tuple(u*F(i,500) for u in rows[i][d]) for i in choices])) for d,cc in channels.items())
            z['common']=rounded(coeff*c)
            for i,row in rows.items():
                group,contact,rest=by_mark(k,i)
                rate=max(map(absmax,row.values()))
                blockval=sum(g.bound_group(*group,12,False))
                if i in choices:
                    z['forward']+=rounded(rate*blockval*dplus(i))
                    for r,d in contact:
                        z['contact']+=rounded(2*absmax(row[d])*ph.bound(12,block([zero]*5+[r,*rest])))
                else:z['reverse']+=rounded(rate*blockval*dminus(i))
            price[str(choices)]=(sum(z.values()),z)
        best=min(price,key=price.get)
        ret[k]=(price[best][0],dict(best=best,cases={key:dict(upper=fmt1(v),**{n:fmt1(w) for n,w in z.items()}) for key,(v,z) in price.items()}))
    return ret

def force_cost():
    # Spatial mean of the pre-projection field bounds D0. The spatial L2
    # norm bounds all nonzero Fourier coefficients at once.
    beta=F('.824')
    v=sum(g.Q(x) for x in g.modes)
    t=sum(K(x)*g.Q(x) for x in g.modes)/3
    def mom(n):
        return sum(comb(n,j)*beta**(n-j)*v**(j//2)*prod(range(1,j,2)) for j in range(0,n+1,2))
    lookup={(1,0):F('1.974'),(3,0):F(-1,6),(0,1):F('.02'),(0,0):-F('2.974')*beta}
    def poly(order):
        z=Counter({(0,0):F(1)})
        for _ in range(order):
            n=Counter()
            for (i,j),m in z.items():
                for (k,l),c in lookup.items():n[i+k,j+l]+=m*c
            z=n
        return sum(c*mom(i)*t**j*prod(range(3,2*j+2,2)) for (i,j),c in z.items())
    base=root(poly(4),4)
    A=g.a.displacement
    T= root(F(g.a.inputs['8']['steps']['4']['gradient'])*81**3,8)
    H=root(prod(range(3,10,2))*t**4,8)
    prices={}
    for r in (1,2):
        def monom(a,b):
            # W^a Z^b in spatial Lr and stochastic L4. Take all factors at L(4*(a+b))
            # in probability. Allocate spatial exponents to W and Z separately.
            if not a:return root(mom(4*b),4)
            p=4*(a+b)
            cost=root(mom(p),p)**b
            e=max(F(),F(a,2)+F(b,p)-F(1,r))
            f=power(122,e)
            mixed=A(0,a,p,0)*f
            if e:
                mixed=sum(comb(a,l)*A(a-l,l,p,0)*power(122,max(F(),F(l,2)+F(b,p)-F(1,r))) for l in range(a+1))
            else:mixed=F(g.a.inputs[str(p)]['s'])**a
            return rounded(cost*mixed)
        t1=F('1.974')*monom(1,0)
        t2=monom(1,2)/2
        t3=monom(2,1)/2
        t4=monom(3,0)/6
        t5=F('.04')*H*T*power(122,F(r-1,8))
        t6=F('.02')*T*T*power(122,F(r-1,2))
        prices[r]=(rounded(base+t1+t2+t3+t4+t5+t6),[base,t1,t2,t3,t4,t5,t6])
    return prices
if __name__=='__main__':
    print(lift())
    print({k:list(map(float,v)) for k,(x,v) in force_cost().items()})
    a,b=basis_table(True)
    s,t=collect(b)
    print(json.dumps({k:v for k,(n,v) in project(a,s).items()},indent=1))
