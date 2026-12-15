"""Deterministic upper moments. Only mode enumeration and interval arithmetic."""
from itertools import product
from collections import Counter
from mpmath import iv
from prices import price

iv.dps=36
R=iv.mpf
sqrt=iv.sqrt

def shells():
    modes=[p for p in product(range(-2,3),repeat=3) if sum(x*x for x in p) in (1,2,5)]
    K={p:9*sum(x*x for x in p) for p in modes}
    assert len(modes)==42 and sum(K.values())+42==1392 and max(K.values())+1==46
    add=lambda a,b:tuple(x+y for x,y in zip(a,b))
    neg=lambda a:tuple(-x for x in a)
    cnt=Counter(add(i,j) for i in modes for j in modes)
    assert cnt.pop((0,0,0))==42 and max(cnt.values())==18
    edge={(i,j) for i in modes for j in modes if K[i]!=K[j] and
          K[i]+K[j]+K.get(add(i,j),-1000)==72}
    assert len(edge)==144
    assert not any((i,neg(j)) in edge for i,j in edge)

def moments():
    w=R('3.36944')
    assert 1392+21*w<1463
    assert sqrt(2*w+w*w)<R('4.26')
    assert sqrt(6*w*w/2)<R('5.84')
    previous=R(1463)
    ans={2:sqrt(previous)}
    for n in range(2,25):
        z=(R('1.8')+sqrt(R('3.24')+6*n))
        p=z*(iv.exp(R('.3')*z-z*z/24)/R('.54'))**(R(1)/n)
        if n==2:
            b=21*R('4.26')+sqrt(19)*R('5.84')
        else:
            b=(21+(n-1)*sqrt(19))*p
        a=(1392+92*(n-1))*previous
        # x^n <= a + b*x^(n-1). Accept only interval-certified upper roots.
        lo,hi=0,10000000000
        while hi-lo>1:
            k=(lo+hi)//2
            x=R(k)/10**6
            if x**n>a+b*x**(n-1):
                hi=k
            else:
                lo=k
        x=R(hi)/10**6
        assert x**n>a+b*x**(n-1)
        previous=x**n
        ans[2*n]=sqrt(x)
    for j in ans:
        print('B',j,ans[j].b)
    for j,u in [(2,'38.25'),(4,'39.15'),(8,'41.47'),(20,'46.63'),(26,'49.07')]:
        assert ans[j]<R(u)

def weights():
    k=R('.008767')
    for q,c,p,L,U in [(R(5)/2,'.512',4,'46.63','15.82'),(R(52)/9,'.267',8,'49.07','29.06')]:
        a=R(c)
        assert R('.25')**(q-2)<a and R('.25')<a
        for i in range(250,4000):
            v=(1-iv.exp(-R(i+1)/1000))**(q-1)
            assert v<a*R(i)/1000
        value=R(L)*(a*k)**(R('.5')/q)
        print('sqrt(rho) B',p,value.b)
        assert value<R(U)
    assert R('39.15')*k**R('.25')<12
    h=R('.001')
    g=h*R('39.15')/sqrt(3)
    d=g+sqrt(2*h/3)*k**R('.25')
    two=h/sqrt(3)*R('41.47')*R('29.06')/2
    one=2*two+sqrt(2*h)*(R(5)/3)**R('.25')*R('15.82')
    assert g<R('.022604') and d<R('.030505') and one<R('1.5') and two<R('.348')
    print('displacement drift, conditional drift, rejection step, quadratic term')
    print(g.b,d.b,one.b,two.b)
    for i in range(3):
        assert price(i,R(0),R(0),R(0),R(0))==0

if __name__=='__main__':
    shells()
    moments()
    weights()
