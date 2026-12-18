"""Deterministic lower bound on the target mean action, independent of all samples."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
def rigorous():
    grid=10**15
    ceil=lambda a,b:(a+b-1)//b
    plus=lambda i,j:tuple(x+y for x,y in zip(i,j))
    sub=lambda i,j:tuple(x-y for x,y in zip(i,j))
    K={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9}
    assert len(K)==123
    p={i:1+v for i,v in K.items()}
    assert sum(Q(1,v) for v in p.values())<Q("4.168")
    # research023/independent.py ceiling version of the covariance recurrence.
    v=defaultdict(int)
    for i,j in product(K,repeat=2):
        v[plus(i,j)]+=ceil(grid,p[i]*p[j])
    d=dict.fromkeys(K,grid)
    for _ in range(5):
        high=sum(ceil(d[i],p[i]) for i in K)
        low=sum(2*grid*grid//(2*q*grid+high) for q in p.values())
        upd={}
        for i,q in p.items():
            b=sum(ceil(d[j]*v[sub(i,j)],grid*p[j]) for j in K)
            den=2*q*grid+low
            upd[i]=min(d[i],ceil(2*q*grid**2,den)+ceil(2*q*grid**2*b,3*den**2))
        d=upd
    assert Q(high,grid)<Q("3.37")
    q={i:z+Q("1.685") for i,z in p.items()}
    m=sum(K[i]/q[i] for i in K)
    t1=t2=Q(0);d=defaultdict(Q)
    for i,j in product(K,repeat=2):
        k=plus(i,j)
        if k not in K:continue
        b=-9*sum(x*y for x,y in zip(i,j))
        h=b/(q[i]*q[j])
        t1+=b*h
        t2+=h*h
        d[k]+=h
    t3=sum(h*h for h in d.values())
    floor=(m*m+4*t1*t1/(2*t1+30*t2+t3))/10**7
    print("trace upper, mean force lower, T1,T2,T3",*map(float,(Q(high,grid),m,t1,t2,t3)))
    print("single step, normalized 64 steps",float(floor),float(64*floor))
    assert floor>Q(".001734")
    assert Q(".11046")<64*floor
    assert 256*floor**2>Q(".0007697")
    return floor
def partition():
    """Variational lower bound. This replaces the statistical *lower* on Z."""
    from mpmath import iv
    iv.dps=45
    c=iv.mpf('2.68')
    K=[9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9]
    assert len(K)==123
    m=sum(1/(x+c) for x in K)
    det=sum(iv.log((x+2)/(x+c)) for x in K)/2
    lo=iv.exp(det+(c-1)*m/2-m*m/8)
    assert lo>iv.mpf('1.27614349974')
    print('Z lower via gamma 2.68',lo.a)
    return lo.a
if __name__=="__main__":
    partition()
    rigorous()
