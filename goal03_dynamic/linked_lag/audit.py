"""Independent sign, polynomial and triangle checks. No proposal or full LP."""
from fractions import Fraction as F
from math import comb,factorial as fac
from collections import Counter
import json
import subcell as s
assert __debug__
N=s.N
def basis(v):
    n=len(v)-1
    return [sum(comb(n,i)*comb(n-i,j-i)*(-1)**(j-i)*v[i] for i in range(j+1))
            for j in range(n+1)]
def bern(x):
    return [sum(F(comb(j,k),comb(N,k))*v for k,v in enumerate(x) if k<=j)
            for j in range(N+1)]
def audit_exp():
    # Integrate with the beta moment recurrence and longer Taylor series.
    total=0
    for i in 'ad':
        r=F(89922 if i=='a' else 80922,250000)
        assert r==s.m.h*(s.m.Q-s.m.q[i])
        for M in (1,8):
            for n in range(N+1):
                w=z=F(1)
                for k in range(1,41):
                    w*=r*(n+k)/(M*k*(N+1+k))
                    z+=w
                z+=2*(r/M)**41/fac(41)
                for a in range(4*M):
                    x=r*a/M
                    pref=sum(x**k/fac(k) for k in range(42))+2*x**42/fac(42)
                    v=pref*z/(M*(N+1))
                    cap=s.moment(i,a,n) if M==1 else s.expense(i,a//M,a%M,M,n)
                    assert v<=cap and cap-v<F(1,10**26)
                    total+=1
    return total
def audit_controls():
    params=s.load('linked_lag/weighted_params')
    data=s.load('diagonal_force/prices')
    price=s.load('linked_lag/prices')
    prior=s.load('linked_lag/weighted')['full']
    q={'a':F('11.974'),'d':F('20.974')}
    total=Counter()
    for i in 'ad':
        for p in range(4):
            tag=i+str(p)
            a=data['labels'][tag]
            def value(label):return F(params.get(label,0),10**15)
            b,d=[basis([value(prefix+tag+'_'+str(n)) for n in range(9)])+[F()]*12
                 for prefix in ('b','bR')]
            c=basis([value('cL'+tag+'_'+str(n)) for n in range(21)])
            P=basis([value('pL'+i+str(20*p+n))/100 for n in range(21)])
            dP=[j*P[j] for j in range(1,21)]+[F()]
            series={
                'late':[u-v for u,v in zip(b,c)],
                'late_R':[g-v-u/250 for g,v,u in zip(d,c,P)],
                'late_M':[u+x*F('101.896')/250+2*q[i]*y for u,x,y in zip(dP,P,c)]}
            for key,w in series.items():
                total[key]+=F(a[key])*sum(abs(y)*s.moment(i,p,n) for n,y in enumerate(bern(w)))
                grid=s.dyadic(bern(w),8)
                for k,g in enumerate(grid):
                    ref=[sum(comb(j,l)*F(k**(j-l),8**j)*w[j] for j in range(l,21))
                         for l in range(21)]
                    assert basis(g)==ref
    for key,x in total.items():
        assert 0<=F(prior['by_term'][key])-x<F(1,10**20)
    rows=s.load('collapse/two')['rows']
    for k,r in price.items():
        t=rows[int(k)]
        assert t['pair'][0] in 'ad' and t['x']<3 and all(v==-1 for _,v in t['rem'])
        x,y,z=map(F,r['unit'])
        A,V,S=[F(r[tag]) for tag in ('A','V','S')]
        assert min(x,y,z)>=0
        assert x+z==min(A,V+S) and y+z==min(V,A+S) and x+y==min(S,A+V)
    assert len(price)==45
    return len(price)
if __name__=='__main__':
    print(json.dumps(dict(exponential=audit_exp(),triangles=audit_controls(),
                          polynomial_blocks=192),indent=1))
