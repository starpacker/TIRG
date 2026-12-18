"""Polarized homogeneous moments. The oracle here is abstract.
No argument implements or draws a physical trajectory.
"""
import math
def product_sum(v,w):
    """sum over prefix(0..n-1) products of v times complementary w's."""
    z=1.
    p=1.
    for a,b in zip(v,w):
        p*=a
        z=b*z+p
    return z
def score(h,prev,curr):
    """Given conditional *accepted* direction samples. No zero denominator."""
    m=len(prev)
    assert m==len(curr) and m>0
    return h*product_sum(prev,curr)-prev[0]*curr[-1]*product_sum(prev[1:],curr[:-1])
def level(draw,rng,n,L,base=False):
    """One unbiased increment for F_n. draw(y) supplies one oracle row (y,R,H).
    draw(None) first draws Y from the reference, then one conditional row.
    The auxiliary thinning coins never simulate a transition of the target.
    """
    assert n>=2 and L>0
    y,r,h=draw(None)
    assert r>=0 and abs(h)<=1
    calls=1
    mass=min(r,L) if base else min(max(r-L,0.),L)
    if mass==0 or rng.random()>=mass/L:return 0.,calls
    def fill(cap):
        nonlocal calls
        v=[]
        while len(v)<n-1:
            _,r,h=draw(y)
            calls+=1
            if rng.random()*cap<r:v.append(h)
        return v
    a=fill(L)
    if base:return L*h*math.prod(a),calls
    b=fill(2*L)
    return L*score(h,a,b),calls
def price(A,B,n):
    return 0. if A==0 else A*(B/A)**n
def coefs(n):
    assert 2<=n<10**8 and n%2==0
    return [2/(j-1) for j in range(2,n+1,2)]
def limit(n):
    # safe envelope for the remaining logarithm on the H=122 dual
    assert n<=10**8
    return 124.
