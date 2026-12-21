"""Rational primal polygon and degree-six integral checks, independent of curve.py."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
from types import FunctionType
import json

assert __debug__
here = Path(__file__).resolve().parent
def read(k):
    return json.loads((here.parent / (k + '.json')).read_bytes())

review = run_path(str(here.parent / 'strong_control_review/verify.py'))
tau = F(read('local_residual/paired')['norm_upper'])
assert 0 < tau < review['tau']
# run_path returns a shallow copy. Do not rebind a stale alias or mutate the original.
old_main = review['main']
main = FunctionType(old_main.__code__, dict(old_main.__globals__, tau=tau),
                    old_main.__name__, old_main.__defaults__)
assert main.__globals__['tau'] == tau < old_main.__globals__['tau']
K, cap, obs, up, fmt = (review[k] for k in ('K','cap','obs','up','fmt'))
rates = read('controlled_tilt/rate')
saved = read('paired_caps/checked')
lam, z = F(62), F('.138')

def polygon():
    # F + d S <= upper. Infer d independently from every shell.
    base = read('controlled_tilt/static')
    weights = {int(k): F(x) for k,x in base['certificate']['weights'].items()}
    assert set(weights) == set(K)
    rows = [base, read('controlled_tilt/combined')]
    for path in sorted(here.glob('*.json')):
        t = json.loads(path.read_bytes())
        if isinstance(t, dict) and {'lam','z','certificate'} <= t.keys():
            rows.append(t)
    lines = {}
    for t in rows:
        assert F(t['lam']) == lam and F(t['z']) == z
        r = t['certificate']
        assert set(map(int,r['weights'])) == set(K)
        d, = {F(x)-weights[int(k)] for k,x in r['weights'].items()}
        h = F(review['static'](r))
        lines[d] = min(h,lines.get(d,h))
    assert {F(0),F('.15'),F('1.4'),F(2)} <= lines.keys()
    # Enumerate the vertices of the upper boundary in (S,F), not the dual weights.
    xs = {F(0), cap}
    for (a,u),(b,v) in combinations(lines.items(),2):
        s = (v-u)/(b-a)
        if 0 < s < cap:
            xs.add(s)
    vertices = [(s,min(h-d*s for d,h in lines.items())) for s in sorted(xs)]
    return weights, vertices

def long(key, params, weights, vertices):
    y,b = map(F,params)
    assert b > y > 0 and b >= F(1,2)
    c = b/y
    # After maximizing over d, the target majorant minus the resulting
    # quadratic form on (HU,G) must be a positive semidefinite square.
    for k,w in weights.items():
        f = F(2,K.count(k)) if k in (9,18,45) else F()
        p = 1+F('.66871')*k
        m = b*b/(c*lam*(2*p+lam))
        aa = b*y*(1+w/(1-f))-m*lam**2
        gg = b*y*z/lam-m
        assert aa>0 and gg>0 and aa*gg==(m*lam)**2
    d = rates[key]
    g = y/(1+lam)
    a,h,j = map(F,d['weighted']['rates'])
    n = a*g+h*g*g+j*g**3
    left = c*n*n + 2*b*up(obs,2)*(n-a*g)
    left += b*y*z/lam*(F(d['sensor']['upper'])*F(d['visible']['upper']))**2
    # Relax e^2 in [0,tau^2] independently of S. Each vertex has a line
    # in rho with intercept I/T - V (upper) and slope V=S-e^2.
    lines = []
    for s,w in vertices:
        for u in (F(),tau*tau):
            loss = left + b*y*w + (s*(1-b)**2+u*(2*b-1))/(c-1)
            lines.append((loss,s-u))
    assert max(l for l,m in lines) < 0
    frac = min(-l/m for l,m in lines if m>0)
    assert 0<frac<1 and max(l+frac*m for l,m in lines)==0
    return -max(l for l,m in lines), max(l+m for l,m in lines), frac

def short(key):
    row = saved[key]
    r = F(row['g'])
    assert r == F('.1322')
    eta = main(F(1),r,True)
    assert eta <= F(row['visible_price']) < eta+F('1e-17')
    a,b,c = map(F,rates[key]['hidden']['rates'])
    lo,lin,quad = row['five_control']
    h = F(16,1000*128)
    # The affine majorant for g makes the squared response a polynomial
    # of degree six. Closed seven-node Newton-Cotes is exact here.
    nodes = [(F(j,6), F(w,840)) for j,w in enumerate((41,216,27,272,27,216,41))]
    for k in range(7):
        assert sum(w*t**k for t,w in nodes) == F(1,k+1)
    q = up(eta,2)
    def response(g):
        m = g*(a+g*(b+c*g))
        return m*(2*q+m)
    total = u = F()
    for i in range(128):
        x = F(2*i+1,256)
        y = (lo+lin*x+quad*x*x)/1000
        assert u<=y<=1
        step = h*(y-u)
        price = sum(w*response(u+step*t) for t,w in nodes)
        total += review['cut'](h*(main(y,F('.1465'))+price))
        u = review['cut'](u+step*(1-h/2+h*h/6))
    assert total <= F(row['five_upper']) < total+F('1.01e-17')
    return total

def run():
    weights,vertices = polygon()
    def floor18(x):
        return fmt(F(x*10**18//1,10**18))
    out = {}
    for k in 'AB':
        row = saved[k]
        gap = long(k,row['gap_control'],weights,vertices)[0]
        _,rate,frac = long(k,row['ratio_and_rate_control'],weights,vertices)
        assert 0<F(row['gap_lower'])<=gap
        assert rate<=F(row['rate_upper'])
        assert 0<F(row['fraction_lower'])<=frac
        out[k] = dict(gap=floor18(gap), rate=fmt(rate), fraction=floor18(frac), five=fmt(short(k)))
    return out

if __name__=='__main__':
    print(json.dumps(run(),indent=1))
