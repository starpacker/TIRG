"""Exact arithmetic tests of allocation and four-copy inequalities."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from mpmath import iv
iv.dps=45
R=iv.mpf
def q(x):return R(x.numerator)/x.denominator
def variance(states,f):
    a=sum(p*f(x) for p,x in states)
    return sum(p*(f(x)-a)**2 for p,x in states)
def allocation():
    for k in range(1,17):
        axes=list(product((Q(-1),Q(1)),repeat=2))
        for n,u,D,r in product((Q(1,3),Q(5,2)),(Q(-1,4),Q(2,3)),(Q(-3,4),Q(1,3)),(Q(1,2),Q(2))):
            cost=Q(0)
            for z,y in axes:
                L=n*z+u*y
                T=r*z+(D+L-r*z)/k
                rem=D+L-T
                if k==1:assert rem==0
                cost+=T*T+(rem**2/(k-1) if k>1 else 0)
            assert cost/4==r*r+(D*D+n*n+u*u-r*r)/k
    print('exact rolling sum and energy identity, lengths 1 through 16')
def four():
    # A nonsymmetric conditional distribution with arbitrary positive action.
    law=[(Q(1,3),Q(-2),Q(3,5)),(Q(1,4),Q(3),Q(1,3)),(Q(5,12),Q(-1,2),Q(4,7))]
    k=4
    m4=sum(p*x**4 for p,x,a in law)
    pair=sum(p*r*(x-y)**4 for p,x,a in law for r,y,b in law)
    assert pair<=8*m4
    a=variance([(p,z) for p,x,z in law],lambda w:w)
    v=variance([(p,x) for p,x,z in law],lambda w:w)
    total=R(0);plain=R(0)
    def gap(xs):return iv.log(sum(iv.exp(x) for x in xs)/len(xs))-sum(xs)/len(xs)
    def root(x):return iv.sqrt((x+abs(x))/2) if x>R('1e-30') else R(0)
    for row in product(law,repeat=k):
        wt=prod(p for p,x,z in row)
        xs=[x for p,x,z in row]
        acts=[z for p,x,z in row]
        disp=iv.sqrt(q(sum((z-sum(acts)/k)**2 for z in acts)))/2
        val=sum(gap([q(t*x) for x in xs]) for t in (-1,1))/2
        target=sum((x-sum(xs)/k)**2 for x in xs)/(2*k)-(max(xs)-min(xs))**4/192
        assert val+R('1e-29')>q(target)
        for t in (-1,1):
            one=gap([q(t*x) for x in xs])
            two=gap([q(t*x-z) for x,z in zip(xs,acts)])
            assert root(two)+disp+R('1e-29')>root(one)
            total+=q(wt)*two/2
        plain+=q(wt)*val
    low=Q(k-1,2*k)*v-Q(k*(k-1),48)*m4
    assert plain>q(low) and root(total)+iv.sqrt(q((k-1)*a))/2>root(plain)
    print('four-copy Taylor and Lipschitz controls checked on 3^4 conditional words')
def binary():
    from math import factorial
    for n in range(1,21):
        M=2**n; xs=[Q(j,20) for j in range(21)]
        # Use the whole probability range, including deterministic flags.
        p=[Q(factorial(n),factorial(k)*factorial(n-k)*M) for k in range(n+1)]
        vals=[xs[(j*17+n)%21] for j in range(n+1)]
        mean=sum(a*b for a,b in zip(vals,p))
        k=sum(a*a*b for a,b in zip(vals,p))
        def h(x):return -q(x)*iv.log(q(x))-q(1-x)*iv.log(q(1-x)) if 0<x<1 else R(0)
        assert h(mean)-sum(q(t)*h(x) for t,x in zip(p,vals))<q(k)+2*iv.sqrt(q(k))/iv.exp(1)
    print('binary flag cross-entropy inequality checked on 20 complete mixtures')
if __name__=='__main__':
    assert __debug__
    allocation();four();binary()
