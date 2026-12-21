"""An analytic counterexample for only the explicitly listed moment projection."""
from cubic_cost import here, F, comb, prod, product, exponent, q, up, out, json
from goal03_dynamic.six_static.check import R, H, frac, rank
from math import isqrt, factorial as fac
from collections import Counter
D = 10**45


def root(a):
    x = isqrt(a.numerator*D*D//a.denominator)
    return F(x,D), F(x+1,D)


def atan(a):
    x = sum(F((-1)**i,(2*i+1)*a**(2*i+1)) for i in range(38))
    return x,x+F(1,77*a**77)


l,u = atan(5)
m,n = atan(239)
pi = 16*l-4*n,16*u-4*m
g = F('3.45')
s = F('5.46')
w0, wd, wc = map(F,('.24','.57','.19'))
delta = F('.115')
assert w0+wd+wc==1


def tails():
    t = q[0]*g*g/2
    # Alternating Taylor integral. From k=180 onward the terms decrease.
    a = sum((-t)**i/(fac(i)*(2*i+1)) for i in range(180))
    b = a+t**180/(fac(180)*361)
    h0 = root(2*q[0]/pi[1])[0]
    h1 = root(2*q[0]/pi[0])[1]
    lo = 1-h1*g*b
    hi = 1-h0*g*a
    assert 0<lo<=hi
    # Explicit upward and downward decimal rounding before powering.
    lo = F(int(lo*D),D)
    hi = F(int(hi*D)+1,D)
    density = h1 * sum((-t)**i/fac(i) for i in range(181))
    density = F(int(density*D)+1,D)
    v=[hi]
    for j in range(1,13):
        v.append(((2*j-1)*v[-1]+g**(2*j-1)*density)/q[0])
    return lo,hi,v


def projected(hi):
    k = 18*wd+45*wc
    result={}
    for name,table,e in [('R',R,None),('H',H,F(0)),('rank',rank,F(1)),('frac',frac,F('.1'))]:
        for r,B in table.items():
            value = hi * up(s,F(r)) * (1 if e is None else e+k)
            assert value<=B,(name,r,float(value/B))
            result[name+str(r)] = out(value/B)
    return result


def mean_max(n,precision):
    # Mean radius of the largest of n independent complex Gaussian variables.
    z=sum((-1)**(i-1)*comb(n,i)*root(F(1,i))[1-i%2] for i in range(1,n+1))
    return root(pi[0]/(4*precision))[0]*z


def moments():
    count = Counter(sum(x*x for x in a) for a in product(range(-3,4),repeat=3))
    assert sum(count[i] for i in range(1,10))==122
    # E||Z_perp||^(2j) from independent chi-squares in each shell.
    v=[1]+[0]*12
    for i in range(1,10):
        z=[prod(count[i]+2*k for k in range(j))/(q[0]+9*i)**j for j in range(13)]
        v=[sum(comb(j,k)*v[k]*z[j-k] for k in range(j+1)) for j in range(13)]
    return v


def check_moments(lo,hi,tv):
    v=moments()
    result={}
    stats=json.loads((here.parent/'six_defect/static.json').read_bytes())['U']
    tail=json.loads((here.parent/'tail/lyapunov.json').read_bytes())
    for p in range(1,13):
        # Off the event X=Z. Bound by the whole Gaussian expectation.
        off = sum(comb(p,k)*exponent(k)/q[0]**k * delta**(p-k)*v[p-k] for k in range(p+1))
        on = (up(tv[p]/lo,F(1,2*p))+s*root(w0)[1])**2
        on += delta*(up(v[p],F(1,2*p))+s*root(1-w0)[1])**2
        value = off + hi*on**p
        ceiling = min(([F(stats[p])] if p<len(stats) else [])+
                      ([F(tail[str(p)]['upper'])] if str(p) in tail else []))
        assert value<=ceiling,(p,float(value),float(ceiling))
        result[p] = dict(upper=out(value),ceiling=str(ceiling))
    return result


def floor(x):
    v=int(x*10**22)
    return str(v//10**22)+'.'+str(v%10**22).zfill(22)


def one():
    assert __debug__
    lo,hi,tv=tails()
    y=g+s*root(w0)[0]
    d=mean_max(6,q[2])+s*root(wd/2)[0]
    c=mean_max(2,q[3])+s*root(wc/2)[0]
    lower = lo*y**6*d**4*c**2/48
    assert lower>F('.00110')
    return dict(Ja6_lower=floor(lower),event=[floor(lo),out(hi)],
                displacement_ratios=projected(hi),U=check_moments(lo,hi,tv))


def report():
    global g, s, w0, wd, wc
    g,s,w0,wd,wc=map(F,('3.45','5.46','.24','.57','.19'))
    small=one()
    g,s,w0,wd,wc=map(F,('3.465','5.62','.30','.51','.19'))
    assert w0+wd+wc==1
    large=one()
    assert F(large['Ja6_lower'])>F('.00136')
    return dict(smaller_U=small,larger_J=large)


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
