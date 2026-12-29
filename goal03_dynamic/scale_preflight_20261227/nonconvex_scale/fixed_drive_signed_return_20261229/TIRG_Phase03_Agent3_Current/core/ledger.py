"""Rational ledger derived from certified interval output. Display inflation for 13 significant digits."""
from fractions import Fraction as Q
from math import factorial as fact
from itertools import product
import re
import sys


def sqrt_upper(x):
    from math import isqrt
    return Q(1+isqrt((10**32*x.numerator)//x.denominator),10**16)


def upper(x):
    return Q(x)+abs(Q(x))*Q(1,10**10)+Q(1,10**95)


def lower(x):
    return -upper(-Q(x))


def field(line,key):
    m = re.search(r"(?:^| )"+key+r" \[(.*?),(.*?)\]",line)
    return lower(m[1]),upper(m[2])


def one(lines,prefix):
    vals=[s for s in lines if s.startswith(prefix)]
    assert len(vals)==1
    return vals[0]


def fixed():
    modes=[v for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9]
    var=sum(1/(9*sum(x*x for x in v)+Q(5,2)) for v in modes)
    c=Q(27,8)+var**2/8-3*var/4
    ec=sum(c**j/fact(j) for j in range(41))+2*c**41/fact(41)
    assert c>Q("2.268") and c<3 and ec<Q("9.665")
    assert (ec-1)/c<2*Q("1.92")
    assert (ec-1-c)/c**2*sqrt_upper(Q(".035138"))<Q(".235")
    # Compare independently against the B08 positive-kernel expansion for two rates.
    x=Q(21,100)
    inv=sum(x**j/fact(j) for j in range(31))
    y=Q(1,50)
    z=sum(y**j/fact(j+1) for j in range(31))/250
    assert Q(".003274977")<z/(inv+2*x**31/fact(31))
    assert (z+2*y**31/fact(32)/250)/inv<Q(".003274978")
    rho=Q("9.526")
    e=Q("2.718")
    assert sum(Q(1,fact(i)) for i in range(10))>e
    d=rho*(9*24/e+sqrt_upper(Q(123))*216*sqrt_upper(1/e**3))/36
    assert d<163
    fee=(sqrt_upper(rho)+sqrt_upper(d))*Q(".028617")
    assert fee<Q(".454")
    delta=sqrt_upper(sum(Q(x)**2 for x in (".011",".289",".053")))
    assert delta<Q(".295") and fee+sqrt_upper(rho)*delta<Q("1.365")
    return rho


def certify(lines,name,rho):
    R=one(lines,"defect 1 ")
    S=one(lines,"defect 2 ")
    low=field(R,"low")[1]
    small=field(S,"low")[1]
    assert field(one(lines,"defect 0 "),"negative")[1]<Q(".028617")
    loss=(Q("1.365")*sqrt_upper(rho)+Q("1.92")*Q("6.577"))*field(R,"total")[1]
    loss+=Q("8.71")*low+Q("1.92")*max(map(abs,field(one(lines,"pW cross "),"cross")))
    loss+=Q(".2")*small+Q(".235")*field(S,"total")[1]
    c1,c2=field(one(lines,"center "),"center")
    a,b=c1-loss,c2+loss
    assert a>Q(".014") and b<Q(".031")
    print(name, "upper loss", uppergrid(loss), "interval",grid(a),uppergrid(b),
          "full scale",grid(2*Q(".003274977")*a),uppergrid(2*Q(".003274978")*b))


def grid(a):
    return f"{a*10**12//1 / 10**12:.12f}"


def uppergrid(a):
    return f"{-( -a*10**12//1) / 10**12:.12f}"


if __name__=="__main__":
    rho=fixed()
    print("PASS secants, gap, score and gradient comparison")
    if len(sys.argv)>1:
        log=open(sys.argv[1]).read().splitlines()
        end=log.index(one(log,"static score error "))+1
        assert one(log,"joint score error ")
        certify(log[:end],"static",rho)
        certify(log[end:],"joint",rho)
        assert field(one(log,"residual all "),"total")[1]<Q(".000028363")
        print("PASS pressure residual")
