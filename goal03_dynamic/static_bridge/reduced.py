"""Two exact stationary reductions checked independently across all original Fourier modes."""
from gaussian import *

@cache
def response(S):
    if not S or len(S)>4:return F()
    z=final(S,())
    if not z:return F()
    return z/rate(S)

def paths_one(P):
    E,M,T=[tuple(sorted(k for k,x in zip(legs,P) if x==n)) for n in range(3)]
    U=tuple(sorted(T+M))
    @cache
    def early(X):
        return sum(f*response(Y) for Y,f in insert(X,E).items())
    for X,c in first(U).items():
        v=early(X)
        if v:yield (rate(U),rate(X)),(rate(T),),c*v
    for X,c in first(T).items():
        for Y,f in insert(X,M).items():
            v=early(Y)
            if v:yield (rate(Y),),(rate(T),rate(X)),c*f*v

def base(C):
    p=Counter()
    for g,c in C.items():
        S=tuple(k for k,x in zip(legs,g) if x>0)
        T=tuple(k for k,x in zip(legs,g) if x==2)
        p[(rate(S),),(rate(T),)]+=c
    return p

def contact(p):
    return sum(c*coeff(a,1)*coeff(b,1) for (a,b),c in p.items())

def run():
    C,W,_=groups()
    ref=json.loads((here.parents[1]/'goal03_sigma/budget.json').read_bytes())['calibration']
    H=tuple(sorted(legs))
    r1=response(H)
    r2=sum(z*response(X) for X,z in first(H).items())/rate(H)
    p=base(C)
    t=contact(p)
    assert t==rate(H)*(q[legs[0]]-q[legs[2]])*F(5,6)
    u=Counter()
    for gp,w in C.items():
        for a,b,z in paths_one(gp):
            u[tuple(sorted(a)),tuple(sorted(b))]+=w*z
    a,b=stationarity()
    assert a+t*r1==0
    T=tuple(sorted((total((legs[0],legs[2])),legs[1],legs[2])))
    k00=-F('.72')*response(T)
    assert b+contact(u)+t*r2==k00
    l,v=map(F,ref['K00'])
    assert l<=k00<=v
    combo=Counter(u)
    combo.update({k:c*r2 for k,c in p.items()})
    check=evaluate(W,combo,k00-b)
    main=json.loads((here/'gaussian.json').read_bytes())
    x=main['order2']['finite_minus_zero']
    y=check['finite_minus_zero']
    low=F(x[0])+F(y[0]);high=F(x[1])+F(y[1])
    lo,hi=map(F,ref['signed_loss'])
    assert low<=-lo and high>=-hi and high-low<F('1e-20')
    assert k00+low<=F(ref['finite'][1]) and k00+high>=F(ref['finite'][0])
    z=evaluate(W,p,t)
    A=list(map(F,z['finite_minus_zero']))
    a1=sorted(r1*w for w in A)
    c1=list(map(F,main['order1']['finite_minus_zero']))
    assert c1[0]+a1[0]<=0<=c1[1]+a1[1]
    return dict(base_H_factor=z,first_static_H=end(r1),second_static_H=end(r2),
                first_contact_cancelled=True,first_finite_cancelled=True,
                second_contact=end(k00),second_stationary_addition=check,
                cutoff_to_second_Gaussian=[end(low),end(high,True)],calibration_matches=True,
                physical_mu_transfer_unpriced=True)
if __name__=='__main__':print(json.dumps(run(),indent=1))
