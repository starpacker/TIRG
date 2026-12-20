"""One-time monomial radii and two-time Hölder prices, exact outward rational arithmetic."""
from fractions import Fraction as F
from math import factorial, prod, comb, ceil
from itertools import product, combinations
from pathlib import Path
from functools import lru_cache
import json

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent/'ten/radii.json'
# Three nonzero conjugate pairs in distinct shells and one real uniform leg.
PREC = tuple(F('2.974')+k for k in (9,18,45,0))
ORDERS = (3,6,12,1)
SHIFT = F('.824')
UNIT = F(1,250)*F(2,9)*F(35,72)


def power(x,e,scale=10**17):
    """Upper enclosure of nonnegative x**e, e>=0 rational."""
    x,e = F(x),F(e)
    assert x>=0 and e>=0
    if e.denominator==1:
        return x**int(e)
    D = e.denominator
    y = ceil(x**e.numerator * scale**D)
    if not y:
        return F(0)
    lo,hi = 0,1<<((y.bit_length()+D-1)//D)
    while hi-lo>1:
        mi = (hi+lo)//2
        if mi**D >= y:
            hi = mi
        else:
            lo = mi
    assert (hi-1)**D < y <= hi**D
    return F(hi,scale)


@lru_cache(None)
def gamma_upper(r):
    """Shift first to reduce log-convexity slack. No special-function library."""
    k = r//1
    assert k>=0
    n = 96
    return factorial(k+n-1)*power(k+n,r-k)/prod(r+j for j in range(n))


def shifted_even(n):
    assert n%2==0
    return sum(comb(n,2*j)*SHIFT**(n-2*j)*factorial(2*j)/
               ((2*PREC[3])**j*factorial(j)) for j in range(n//2+1))


@lru_cache(None)
def zmom(j,v,centered):
    if v==0:
        return F(1)
    if j<3:
        return gamma_upper(1+v/2)*power(1/PREC[j],v/2)
    if not centered:
        i = v//2
        return shifted_even(2*i)*power(shifted_even(2*i+2)/shifted_even(2*i),v/2-i)
    # pi > 3.14159, verified by the alternating Machin formula below.
    return gamma_upper((1+v)/2)*power(2/PREC[3],v/2)*power(1/F('3.14159'),F(1,2))


def zprice(ix,p,centered):
    d = sum(ix)
    if not d:
        return F(1)
    return power(prod(zmom(j,F(n*p,d),centered) for j,n in enumerate(ix)),F(d,p))


def wprice(ix,p):
    d = sum(ix)
    if not d:
        return F(1)
    # Conditional on a field, average over the cubic group. Hölder over the
    # shells, then weighted AM-GM for allocating the common displacement norm.
    orient = F(1,prod(o**n for o,n in zip(ORDERS,ix)))
    # If one orbit has exponent >= 2, bound all other modes by shell maxima.
    for n,o in zip(ix,ORDERS):
        if n*p>=2*d:
            orient = min(orient,F(1,o**d))
    split = prod(F(n,d*(2 if j<3 else 1))**n for j,n in enumerate(ix))
    return power(split,F(1,2))*power(orient,F(1,p))


def polynomial(ix,p,centered=True):
    assert p>=sum(ix) and p>=2 and len(ix)==4
    poly = [F(0)]*(sum(ix)+1)
    for w in product(*(range(n+1) for n in ix)):
        z = tuple(n-m for n,m in zip(ix,w))
        multiplicity = prod(comb(n,m) for n,m in zip(ix,w))
        poly[sum(w)] += multiplicity*wprice(w,p)*zprice(z,p,centered)
    return poly


def value(ix,p,w,centered=True):
    return sum(c*w**n for n,c in enumerate(polynomial(ix,p,centered)))


def groups(W,centered):
    E = {p:value((0,2,1,0),p,w) for p,w in W.items() if p>=3}
    L = {p:value((1,0,0,6),p,w,centered) for p,w in W.items() if p>=7}
    return E,L


def optimal(E,L):
    # A linear program in the logarithms has at most three active endpoints.
    # On the Hölder line one side can accordingly use a single order.
    rows = {}
    for e,l in product(E,L):
        if F(3,e)+F(7,l)<=1:
            rows[f'{e},{l}'] = E[e]*L[l]
    for U,V,a,b in ((E,L,3,7),(L,E,7,3)):
        for u in U:
            for i,j in combinations(sorted(V),2):
                weight = (1-F(a,u)-F(b,j))/(F(b,i)-F(b,j))
                if 0<weight<1:
                    key = [str(u),f'{weight}*{i} + {1-weight}*{j}']
                    if U is L:
                        key.reverse()
                    rows[','.join(key)] = U[u]*power(V[i],weight)*power(V[j],1-weight)
    key = min(rows,key=rows.get)
    return key,rows[key]


def area():
    # Integrate exp(-sum_i z_i t_i) on {t>=0,sum t_i<=1}, using
    # the even Maclaurin polynomial. h=.004 is already in UNIT.
    rates = [(9+(1+2*i)*PREC[3])/250 for i in range(3)]
    upper = sum((-1)**sum(j)*prod(z**n for z,n in zip(rates,j))/factorial(sum(j)+3)
                for j in product(range(7),repeat=3) if sum(j)<=6)
    assert 0<upper<F(1,6)
    return upper


def display(x):
    n = ceil(x*10**14)
    return f'{n//10**14}.{n%10**14:014d}'


def radial(W):
    modes = {i:9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3)
             if sum(t*t for t in i)<=9}
    assert len(modes)==123
    curl = {i:2*F('.02')**2*sum((k-modes[t])**2 for j,k in modes.items()
             if (t:=tuple(-x-y for x,y in zip(i,j))) in modes) for i in modes}
    assert max(curl.values())==F(34992,625) and curl[(0,0,0)]==0
    def bound(mult,b,p,w):
        # Gaussian quadratic form, moments by cumulants.
        assert p%2==0
        m = [F(1)]
        for n in range(1,p//2+1):
            def term(j):
                kappa = (2**(j-1)*sum((a/(PREC[3]+modes[i]))**j for i,a in mult.items())
                         +j*b*b*(2/PREC[3])**(j-1))
                return m[n-j]*factorial(n-1)*kappa/factorial(n-j)
            m.append(sum(term(j) for j in range(1,n+1)))
        return display(power(m[-1],F(1,p))+w*power(max(mult.values()),F(1,2)))
    out = {}
    for key,b,predicate in [('X',SHIFT,lambda k:True), ('Y',0,lambda k:True),
                            ('X0',SHIFT,lambda k:k==0),('Y0',0,lambda k:k==0),
                            ('nonzero',0,lambda k:k>0)]:
        coeff = {i:F(1) for i,k in modes.items() if predicate(k)}
        out[key] = {p:bound(coeff,b,p,w) for p,w in W.items()}
    out['curl_L4_from_W6'] = bound(curl,0,4,W[6])
    pulse_lower = F(1,8)*F(1,6)*20**3*F(comb(6,3),64)
    assert pulse_lower==F(625,12) and F(out['Y0'][6])**6<8<pulse_lower
    out['excluded_old_pulse_Y0_sixth_moment_lower'] = str(pulse_lower)
    return out


def result(W):
    def atan(t,n):
        return sum(F((-1)**j,(2*j+1)*t**(2*j+1)) for j in range(n))
    assert 16*atan(5,8)-4*atan(239,3)>F('3.14159')
    output = dict(scope='single ten-leg monomial, far part only, no dynamic cancellation claimed',
                  wasserstein_upper={str(p):str(w) for p,w in W.items()},
                  stationary_Lp_norms=radial(W),
                  attenuated_factor_upper=display(UNIT*area()))
    for centered,tag in [(True,'centered_Y0'),(False,'original_X0')]:
        E,L = groups(W,centered)
        k,x = optimal(E,L)
        output[tag] = dict(early_norm={p:display(v) for p,v in E.items()},
                           late_norm={p:display(v) for p,v in L.items()},
                           orders=k,absolute_moment=display(x),one_channel=display(x*UNIT*area()))
    output['sensitivity_only_at_common_p10'] = {
        w:display(UNIT*area()*value((0,2,1,0),10,F(w))*value((1,0,0,6),10,F(w)))
        for w in ['0','.1','.2','.25','.5','1']}
    return output


if __name__=='__main__':
    assert __debug__
    data = json.loads(INPUT.read_text(encoding='utf-8-sig'),parse_float=F)
    print(json.dumps(result({int(p):F(w) for p,w in data['W'].items()}),indent=2))
