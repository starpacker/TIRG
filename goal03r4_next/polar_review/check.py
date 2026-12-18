"""Exact toy-law checks including zero mass, terminal coefficient and oracle separation."""
from fractions import Fraction as F
from itertools import product
from random import Random
from coupled import increment,budget,weights,robust
A=[(F(1,5),F(0),F(0)),(F(1,4),F(2,9),F(-2,3)),
   (F(1,10),F(9),F(1)),(F(9,20),F(12,7),F(-3,5))]
def exact(rows,L,n=4):
    a=[p*min(r,L) for p,r,h in rows]
    b=[p*min(r,2*L)-u for (p,r,h),u in zip(rows,a)]
    h=[z for p,r,z in rows]
    u=sum(a);v=sum(b);q=u+v
    assert 0<=v<=u and q<=2*L
    if q==0:
        assert all(z==0 for z in a+b)
        return
    x=sum(t*g for t,g in zip(a,h))/u
    z=sum((t+s)*g for t,s,g in zip(a,b,h))/q
    atom=[(t/q,0,g,g) for t,g in zip(a,h) if t]
    atom.extend((s*t/(q*u),1,f,g) for s,f in zip(b,h) for t,g in zip(a,h) if s*t)
    assert sum(t[0] for t in atom)==1
    # Integrate the inner geometric failures exactly. Omit all replacements
    # for the all-changed branch, which never uses their values.
    mean=[F(0)]*(n+1);second=[F(0)]*(n+1)
    c=[0,0,2,0,124];signed=[0,F(-1,3),0,F(5,6),F(-1,5)]
    mix=F();mix2=F();work=F(n)
    for w in product(atom,repeat=n):
        p=q/(2*L)
        m=0;new=old=1
        out=[F()]
        for j,(prob,flag,f,g) in enumerate(w,1):
            m+=flag;p*=prob
            new*=f;old*=g
            out.append(2*L*(new-F(j-m,j)*old))
        work+=p*(m if m<n else 0)*L/u
        for j,t in enumerate(out):
            mean[j]+=p*t;second[j]+=p*t*t
        mix+=p*sum(t*g for t,g in zip(c,out))**2
        mix2+=p*sum(t*g for t,g in zip(signed,out))**2
    for j in range(1,n+1):
        assert mean[j]==q*z**j-u*x**j
        assert second[j]<=2*L*v*j*(2-F(1,j))**2
    def envelope(d):
        return 2*L*v*sum(sum(abs(d[j])*(2-F(1,j)) for j in range(k,n+1))**2 for k in range(1,n+1))
    assert mix<=envelope(c) and mix2<=envelope(signed)
    assert work==n+n*v/(2*u)*(1-(v/q)**(n-1))
    assert work<=n*(F(3,2)-F(1,2**n))
def lower(n):
    # Four equal aliases for each group, including both reversed observations.
    th=F(19,20)
    def x(i,t):return (n+i*t*th)/(n+i)
    def g(j):
        k=j-1
        return x(2,1)**k-x(2,-1)**k-(x(1,1)**k-x(1,-1)**k)/2
    assert g(n)>=F(1,4)
    slope=sum(F(2*j,j-1)*g(j) for j in range(2,n+1,2))
    assert all(g(j)>=0 for j in range(2,n+1,2))
    assert slope>=F(n,20)
    return float(g(n)),float(slope/n)
def smoke():
    # Bounded quota inside every independent synthetic batch.
    rng=Random(131719)
    def batch(m,quota):
        left=quota
        class Exhausted(Exception):pass
        def draw(y):
            nonlocal left
            if left==0:raise Exhausted
            left-=1
            return 1,*( (1.,1.) if rng.randrange(2) else (2.,-1.) )
        out=[]
        try:
            for _ in range(m):
                a,_=increment(draw,rng,4,1)
                out.append(a[2])
        except Exhausted:return None
        return sum(out)/m
    print('seeded toy bounded-work median, exact',robust(batch,17,512,4),1/6)
    class Zero:
        def random(self):return .6
    for base in (0,1):
        assert increment(lambda y:(1,0.,0.),Zero(),4,1.,base)==([0.]*5,1)
        z,w=increment(lambda y:(1,2.,-1.),Zero(),4,1.,base)
        assert z==[0.,-1.,1.,-1.,1.] if base else z==[0.,-2.,2.,-2.,2.]
        assert w==4
if __name__=='__main__':
    assert __debug__
    for L in (F(1,4),F(1),F(2),F(8),F(20)):exact(A,L)
    exact([(F(1),F(0),F(0))],F(1))
    print('exact finite tests passed, including degrees 1 to 4 and mixed signs')
    print('N, coefficient of L eta: low, high, terminal only, old terminal, normalized slopes')
    for n in (4,8,12,32,128,512):
        low=budget(weights(n))[1];high=budget(weights(n,124))[1]
        assert low<=36*n and high<=2*n*(248+18**.5)**2
        print(n,low,high,2*n*(2-1/n)**2,(2*n-1)**2,*lower(n))
    smoke()
