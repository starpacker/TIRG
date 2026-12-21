"""Direct test w -> ||w||^p / p. Proves upper bounds, not impossibility."""
from wick import I,K,q,root,sums,F,json,here
from math import prod,ceil
assert __debug__
def power(x,a):
    a=F(a)
    return root(F(x)**a.numerator,a.denominator)
def fmt(x):
    return str(F(ceil(x*10**12),10**12))
R,N,A,B=[{int(p):root(F(v),int(p)) for p,v in d.items()} for d in json.loads((here/'analytic.json').read_bytes())]
variance=[sum(K[j]**2/(q[j]*K[i]*K[k]) for j in I if (k:=sums[i][j]) is not None and K[k]) for i in I if K[i]]
assert max(variance)<11 and sum(variance)<284
def grid(name):
    return {F(p):F(v['cost']) for p,v in json.loads((here.parent/name).read_bytes())['bounds'].items()}
M=grid('channel/rates.json')
E=grid('force_cv/costs.json')
S={6:F('.4762')**6,8:F('.7532')**8,10:F('1.0534')**10,12:F('1.3552')**12,14:F('1.6545')**14}
J={p:min(E.get(p,10**9)*F(10,9),M[p]) for p in M}
aux={int(p):F(v['cost']) for p,v in json.loads((here/'forces.json').read_bytes())['bounds'].items()}
def estimate(p,x,schedule):
    terms=[]
    for d,r in enumerate(schedule):
        t=p+2
        # u^d t^{p-2} (G+t^2)^I, factoring D_p^a (s^{t-2}(G+t^2))^w.
        i=1 if not d else F(1,2)
        a=(t*(1-F(1,r))-p-max(0,d-1))/(t-p)
        w=1-F(1,r)-a
        b=p-2+2*i-a*p-2*w
        assert 0<=a<1 and w>=0 and b>=0 and b+d==t*w-2*w
        c=power(10 if i-a-w<=0 else 82,i-a-w)
        if d:
            v=A[r] if d==1 else B[r]
            c*=power(b/(b+d),b/2)*power(d/(b+d),F(d,2))/2
        else:
            v=root(284*11**(r//2-1)*prod(range(1,r,2)),r)
            c/=50
        terms.append(c*v*power(J[t],w)*power(x,p*a-p))
    terms.extend((root(F('1.1974'))*R[p]/x*power(10,-F(1,2)+F(1,p)),
               (p-1)*N[p]**2/x**2*power(10,-1+F(2,p))))
    assert sum(terms)<F('.9514')
    return dict(x=str(x),orders=schedule,terms=list(map(fmt,terms)),
                transverse_upper=fmt(x*power(10,-F(1,p))),existing_upper=fmt(root(J[p]/10,p)),
                separate_static_H_upper=fmt(root(aux[p],p)))
data={6:('.615',(8,4,8)),8:('.934',(16,6,10)),10:('1.245',(24,6,12)),12:('1.581',(28,8,14))}
if __name__=='__main__':
    print(json.dumps({p:estimate(p,F(x),sched) for p,(x,sched) in data.items()},indent=2))
