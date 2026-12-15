"""Scalar local B flux polynomials. Independent exact second moments."""
from collections import Counter,defaultdict
from itertools import product,combinations,combinations_with_replacement
from math import comb,prod,factorial,lcm,isqrt
from fractions import Fraction as F

vectors = [v for v in product(range(-3,4), repeat=3) if sum(t*t for t in v)<=9]
assert len(vectors)==123
k = [9*sum(x*x for x in v) for v in vectors]
q = [x+2 for x in k]
common = lcm(*q)
inv = [common//x for x in q]
orbit = (9,18,45)
weights = (100,84,-61)
normal = 24*100*300
momentum = [a+31*b+31**2*c for a,b,c in vectors]
ids = {x:i for i,x in enumerate(momentum)}
assert len(ids)==123 and all(momentum[i]==-momentum[122-i] for i in range(123))

def fluxes():
    pairs,triples = defaultdict(list),defaultdict(list)
    for i,j in combinations_with_replacement(range(123),2):
        target=ids.get(momentum[i]+momentum[j])
        if target is None or k[target] not in orbit:
            continue
        pairs[target].append((i,j,3*(k[i]+k[j]-k[target])*(1 if i==j else 2)))
    for i,j,l in combinations_with_replacement(range(123),3):
        target=ids.get(momentum[i]+momentum[j]+momentum[l])
        if target is None or k[target] not in orbit:
            continue
        mult = 1 if i==l else 3 if i==j or j==l else 6
        triples[target].append((i,j,l,-50*mult))
    T = [a for a in product(*[[i for i in range(123) if k[i]==K] for K in orbit])
         if sum(momentum[i] for i in a)==0]
    assert len(T)==24
    f4,b5,b3 = Counter(),Counter(),Counter()
    for t in T:
        for n,(x,c) in enumerate(zip(t,weights)):
            i,j = t[(n+1)%3],t[(n+2)%3]
            b3[tuple(sorted(t))] -= 300*c*(1+k[x])
            for u,v,a in pairs[x]:
                f4[tuple(sorted((i,j,u,v)))] += c*a
            for u,v,w,a in triples[x]:
                b5[tuple(sorted((i,j,u,v,w)))] += c*a
    return f4,b5,b3


def lower(raw):
    out = Counter()
    for t,c in raw.items():
        for i,j in combinations(range(len(t)),2):
            if t[i]+t[j]==122:
                out[t[:i]+t[i+1:j]+t[j+1:]] += c*inv[t[i]]
    return out


def wick():
    f4,b5,b3 = fluxes()
    f2 = lower(f4)
    f0 = lower(f2)
    assert not lower(b3)
    b = lower(b5)
    b1 = lower(b)
    for t,c in b3.items():
        b[t] += c*common
    return [[(f0,2*normal*common**2),(f2,normal*common),(f4,normal)],
            [(b1,2*normal*common**2),(b,normal*common),(b5,normal)]]


def measure(block,den):
    n = len(next(iter(block)))
    levels = [Counter() for _ in range(n//2+1)]
    for t,c in block.items():
        assert len(t)==n and sum(momentum[i] for i in t)==0
        if not c:
            continue
        pref = c*c*prod(inv[i] for i in t)
        if len(set(t)) != n:
            pref *= prod(factorial(v) for v in Counter(t).values())
        levels[0][0] += pref
        if n>=2:
            for i in t:
                levels[1][momentum[i]] += pref
        if n>=4:
            for i,j in combinations(t,2):
                levels[2][momentum[i]+momentum[j]] += pref
    base = den**2 * common**n
    for a,C in enumerate(levels):
        assert all(C[x]==C[-x] for x in C)
        assert sum(C.values())==levels[0][0]*comb(n,a)
    return n,[(levels[min(a,n-a)],base*comb(n,a)) for a in range(n+1)]


def sqrtup(x):
    return F(isqrt(int(x*10**48))+1,10**24)


def moments(poly):
    H = dict(measure(b,d) for b,d in poly)
    second = F()
    for n,h in H.items():
        x,d = h[0]
        v = F(x[0],d)
        print("Wick",n,"L2 squared",float(v))
        second += v
    fourth = Counter()
    for n in H:
        for m in H:
            for h in range(min(n,m)+1):
                l = n+m-2*h
                if not h:
                    # Expand the two symmetrizers by numbers of exchanged legs.
                    high = F()
                    for j in range(min(n,m)+1):
                        X,a = H[n][j]
                        Y,b = H[m][j]
                        high += F(comb(n,j)*comb(m,j)*sum(v*Y.get(-p,0) for p,v in X.items()),a*b)
                    fourth[l] += sqrtup(high)
                    continue
                X,a = H[n][n-h]
                Y,b = H[m][m-h]
                t = sum(v*Y.get(-p,0) for p,v in X.items())
                fourth[l] += sqrtup(F(t*comb(n,h)*comb(m,h)*comb(l,n-h),a*b))
    print('fourth by degree',[(n,float(x*x)) for n,x in sorted(fourth.items())])
    return second,sum(x*x for x in fourth.values())


def check_point():
    # Optional floating diagnostic independent of any sample or RNG.
    from local import abc, space, spec, np
    x = np.arange(123)
    x = (np.sin(.73*x)+1j*np.cos(.971*x))/np.sqrt(q)
    x = (x+x[::-1].conj())/2
    y = space(x[None,:])
    f = .01*(2*spec(y*space((k*x)[None,:]))-np.array(k)*spec(y*y))
    b = -spec(y**3)/6-(np.array(k)+1)*x
    pair = np.roll(x[abc],1,axis=1)*np.roll(x[abc],-1,axis=1)
    def V(d):
        return (d[0,abc]*pair).real.mean(0)@(np.array(weights)/100)
    def value(C):
        return sum(c*prod(x[j] for j in term) for term,c in C.items())/normal
    f4,b5,b3 = fluxes()
    err = max(abs(value(f4)-V(f)),abs(value(b3)+value(b5)-V(b)))
    assert err < 1.e-13
    print("Deterministic point absolute discrepancy",err)


def run():
    out = {}

    for name,poly in zip(("active f","passive b"),wick()):
        print(name)
        if name=="active f":
            mean = F(poly[0][0][()],poly[0][1])
            print("mean",mean,float(mean))
        s,t = moments(poly)
        print("second exact",s,float(s))
        print("fourth upper",float(t),"ratio",float(t/s**2))

        out[name] = (s,t)
    (f2,f4),(b2,b4) = out.values()
    assert F("1.9749386672e-5") < f2 < F("1.9749386673e-5")
    assert F("9.5907364616e-6") < b2 < F("9.5907364617e-6")
    assert f4 < F("2.685e-9") and b4 < F("1.262e-8")
    return out


if __name__ == "__main__":
    import sys
    run()
    if "--point" in sys.argv:
        check_point()
