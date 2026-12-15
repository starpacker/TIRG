"""Time-resolved cutoff, original passive MH gate, exact integer dimensions."""
from itertools import product, combinations_with_replacement
from math import prod
from budget import R, iv, hit, probs, dimensions, radius, logtail

w = (1, 2, 4, 5, 6)


def temporal():
    h, p, b, z = R('.001'), R('1.875'), R('.2'), R('1.055')
    q = p/(p-1)
    v = list(map(R, ['.000747', '.000438', '.000223']))
    k = [10, 19, 46]
    av = [(1-h*x/2)**2*y for x, y in zip(k, v)]
    s = [35, 15, 8, 6, 6]
    u, M = [], R(1)
    for j in range(5):
        r, y = R(s[j]-1)/(s[j]+1), z**w[j]
        assert r*y < 1
        M *= ((1-r*r)/(1-r*r*y*y))**3
        u.append((y-1)/(2*(s[j]+1+(s[j]-1)*y)))
    phase = 3*iv.sqrt(M*iv.exp(max(u)*10*R('.2')/v[0])/z**3301)
    print('h=30 phase stress, L1 per direction',phase.b)
    # Bare integral U(x)=∫x^4/24 and discarded mass.
    bare = [1+9*sum(t*t for t in a) for a in product(range(-3,4), repeat=3)
            if sum(t*t for t in a)<=9]
    assert len(bare)==123
    EU = sum(1/R(y) for y in bare)**2/8
    exc = 2*hit(14, probs[140])+2*hit(14, 5*iv.exp(EU-128))
    # Single-frame Gibbs and time-difference (dct) bounds.
    static = [1-10*p*u[0]/(x*y) for x, y in zip(k, v)]
    lam = [2-2*iv.cos(iv.pi*j/5) for j in range(1,5)]
    vel = [1-16*h*q*(1+b)*a/(d*y) for a,d in zip(u[1:],lam) for y in av]
    assert min(static+vel) > 0
    core = (1+1/b)*max(u[1:])*5*iv.sqrt(6)*(24*128)**R('1.5')*(h/12)**2/min(av)
    M *= iv.exp(core)*prod(static)**(-1/p)*prod(vel)**(-1/q)
    print('static, temporal minimum margins', min(static).a, min(vel).a)
    print('EU, cubic exponent, total mgf bound', EU.b, core.b, M.b)
    for N in [3000, 3100, 3200, 3300]:
        cost = 3*iv.exp(14)*iv.sqrt(M/z**(N+1))
        print('weighted N, bulk, exceptional, total',N,cost.b,exc.b,(cost+exc).b)
    assert cost+exc < R('7.87e-22')
    h0, excess = logtail()
    H, t = R(131), R(11)
    a = (H-4*t)/(8*t)
    excess += (h0-H)*hit(t,2*probs[110])+iv.exp(-a*H+4*t*a*(a+1))/a
    for arm, step in [('A',2),('B',1)]:
        gap = cost+exc+radius(54, step)
        print(arm, 'L1, lower, upper, residual fees', gap.b, ((iv.log(3)+R(4)/3)*gap).b,
              (262*gap+excess).b, (6*gap).b)


def lattice(N, arm, rev):
    # Time DCT turns reversal into (-1)^k. For h>=0 take z^h coefficient
    # of prod [(1-z*x_i)(1-x_i/z)]^-1 by partial fractions.
    c = []
    for i,a in enumerate(w):
        eps = (-1)**(i*rev)
        sign, shift, terms = 1, 0, []
        for j,b in enumerate(w):
            sigma = eps*(-1)**(j*rev)
            terms.append((a+b,sigma))
            if j!=i:
                terms.append((abs(b-a),sigma))
                if b<a:
                    sign *= -sigma
                    shift += a-b
        c.append((sign,shift,terms))
    def charge(limit, factors):
        if limit < 0:
            return 0
        val = [1]*(limit+1)
        for l, sign in factors:
            if sign == 1:
                for j in range(l,limit+1):
                    val[j] += val[j-l]
            else:
                for j in range(l,limit+1):
                    val[j] -= val[j-l]
        return val[-1]
    d = 0
    for i,j in combinations_with_replacement(range(5),2):
        for k in range(5):
            if arm == 'B' and k<j:
                continue
            if arm == 'B':
                m = 3 if i==j or j==k else 6
                if i==j==k:
                    m = 1
            else:
                m = 1 if i==j else 2
            a = 2 if arm == 'A' else 1
            val = [c[i],c[j],c[k]]
            const = m*prod(term[0] for term in val)
            top = 2*N-sum(term[1] for term in val)
            step = w[i]+w[j]+a*w[k]
            sigma = (-1)**((i+j+a*k)*rev)
            terms = sum((term[2] for term in val),[])+[(step,sigma)]
            d += const*(charge(top,terms)+sigma*charge(top-step,terms))
    selfdual = charge(N,[(a,1) for a in w]*3)
    return d, selfdual


def count(N, arm):
    d, f = lattice(N,arm,0)
    r, _ = lattice(N,arm,1)
    m, v = d+r+2*f, d-r
    assert m%4 == v%4 == 0
    return d,r,m//4,v//4


def brute(arm):
    # Direct evaluation on DCT monomials of weighted degree <=6.
    ks = {'A':[(1,0),(1,1),(1,2)],'B':[(1,0),(1,1),(-2,-1)]}[arm]
    legs = [(a,j,sgn*k[0],sgn*k[1]) for j,a in enumerate(w)
            for k in ks for sgn in (1,-1)]
    def rec(budget, start, u, v, sign):
        d = int(u==v==0)
        r = d*sign
        for i in range(start, len(legs)):
            a,j,x,y = legs[i]
            if a>budget:
                break
            dc,rc = rec(budget-a,i,u+x,v+y,sign*(-1)**j)
            d += dc
            r += rc
        return d,r
    return rec(6,0,0,0,1)


if __name__ == '__main__':
    temporal()
    for arm in 'AB':
        assert count(3,arm)[:2]==brute(arm)
        d = count(3300,arm)
        print('camera, identity, reversal, m, d',arm,*d)
        print('compression of full antisymmetric list', dimensions(2300,arm)[3]/d[3])
