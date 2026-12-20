"""Stationary current identity for the real 123-mode generator. No sample inputs."""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import factorial
import json, sys, hashlib
from mpmath import iv
from mpmath.libmp import to_rational

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'goal03_sigma/check'))
import reference
assert __debug__
iv.dps = 55
R = iv.mpf


def r(x):
    x=Q(x)
    return R(x.numerator)/x.denominator


def endpoint(x,high=True,digits=16):
    z=Q(*to_rational(x._mpi_[int(high)]))*10**digits
    n=-(-z//1) if high else z//1
    return ('-' if n<0 else '') + str(abs(n)//10**digits)+'.'+str(abs(n)%10**digits).zfill(digits)


def convolution():
    n = {k:sum(x*x for x in k) for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9}
    assert len(n)==123
    c=defaultdict(Q)
    v=defaultdict(int)
    for i,j in product(n,repeat=2):
        k=tuple(a+b for a,b in zip(i,j))
        if k not in n or not n[k]:continue
        c[k]+=Q(2*n[k],n[i]+n[j])
        v[k]+=(9*(n[i]-n[j]))**2
    K=max(c.values())
    assert K < Q('78.05')
    return K,2*Q('.02')**2*max(v.values())


def movie():
    _,raw=reference.algebra()
    out = defaultdict(Q)
    for k,w in raw.items():
        t=tuple(i-min(k) for i in k)
        out[t[:2]+tuple(sorted(t[2:]))]+=w
    assert len(out)==60 and sum(map(abs,out.values()))==Q(475,12)
    assert max(map(max,out))==4
    for k,w in out.items():
        t=tuple(max(k)-i for i in k)
        assert out[t[:2]+tuple(sorted(t[2:]))]==-w
    return out


def compute():
    K,dB2=convolution()
    g=Q('.02')
    kappa=Q(2)-Q('.18')**2*Q(3,4)
    # Integral of exp(lambda*R) using 64 terms and a two-step ratio.
    m=[Q(1),Q(28)]
    for j in range(2,161):m.append((123+2*(j-2))*m[j-2]/Q('.16'))
    assert m[1]**2>m[2]
    def mgf(z):
        assert z<=Q('.5')
        def term(j):return m[j]*z**j/factorial(j)
        ratio=Q(123+2*64,65*66)*z*z/Q('.16')
        assert ratio<1
        return r(sum(term(j) for j in range(64))+(term(64)+term(65))/(1-ratio))
    def rate(order,p):
        eta=Q(1) if order==1 else Q(1,2)
        l=p*g*g*K/(4*eta*kappa)
        damping=order+(order-1)*9*(1-eta)-246*l/p
        return l,damping
    one=rate(1,Q(2))[1]
    lam,two=rate(2,Q(2))
    assert one>Q('.01') and two>Q('2.60')
    h=Q(1,250)
    def tangent(p):
        l,d=rate(1,p)
        return mgf(l)**(R(1)/p)*iv.exp(-r(min(0,d)*4*h))
    c16,c64=tangent(16),tangent(64)
    def M(n,p):return r(m[n*p//2]/2**(n*p//2))**(R(1)/p)
    def D(n,p):return n*M(n-1,p) if n else R(0)
    def word(n,mid,last):
        return c16**2*D(n,16)*(D(mid,32)*M(last,32)+M(mid,32)*c64*D(last,64))
    total=R(0)
    table=defaultdict(Q)
    for t,w in movie().items():
        times=sorted(set(t))
        assert len(times) in [2,3]
        a,b=t.count(0),t.count(times[-1])
        c=4-a-b
        s,u=times[1],times[-1]-times[1]
        if c==0:  # No nested leg, second P has lag zero.
            total+=r(abs(w)*s/h)*c16**2*D(a,16)*D(b,16)
        else:
            total+=r(abs(w)/h)*(s*word(a,c,b)+u*word(b,c,a))
        table[a,c,b]+=abs(w)
    B=r(dB2**2*m[2])**(R(1)/4)
    C=B*iv.sqrt(mgf(lam))*total/r(two)
    # In d(partial_st alpha) only words with all extreme slots populated survive.
    b=[R(0),R(82),r(81*g)*iv.sqrt(123),r(Q(123,6))]
    full=R(0)
    for i,j,z in reference.wedge():
        if i==j: continue
        for k,w in enumerate(reference.placements):
            slots=(i,1,j,k)
            n0,n1,n2=[slots.count(t) for t in range(3)]
            for d in range(1,4):
                full+=r(w*n0*n2*(n1+2+2*d))*b[d]*r(m[2*(1+d)])**(R(1)/4)
    C0=B*iv.sqrt(mgf(lam))*full/r(two)
    bounds={T:endpoint(C*iv.exp(-r(T*two)),digits=24) for T in (0,8,12,16,20)}
    loss={T:endpoint((C+C0)*iv.exp(-r(T*two)),digits=24) for T in (0,8,12,16,20)}
    assert R(bounds[16])<R('1e-7')
    assert R(loss[8])<R('1e-7')
    return dict(object='physical continuous stationary M1, O_Sigma/h^2',
            active_K=str(K),curl_coefficient_squared=str(dB2),radial_kappa=str(kappa),
            tangent_p2_rate_lower=endpoint(r(one),False),
            exterior_square_p2_rate_lower=endpoint(r(two),False),
            exterior_p2_prefactor_upper=endpoint(iv.sqrt(mgf(lam))),
            full_curl_L4_upper=endpoint(B),
            tangent_p16_upper=endpoint(c16),tangent_p64_upper=endpoint(c64),
            word_weights={str(k):str(v) for k,v in sorted(table.items())},
            combined_gradient_weight_upper=endpoint(total),
            tail_abs_upper_by_lookback=bounds,
            local_curl_gradient_upper=endpoint(full),
            loss_tail_abs_upper_by_lookback=loss,
            short_integral_value=None,sign='OPEN',
            weight_source=hashlib.sha256(Path(reference.__file__).read_bytes()).hexdigest())


if __name__=='__main__':
    print(json.dumps(compute(), indent=2))
