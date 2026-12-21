"""Single-character Wick sweeps. The residual field is evaluated at three fixed modes."""
from size import *
import sys
from itertools import combinations,combinations_with_replacement
from math import ceil
from importlib.util import module_from_spec,spec_from_file_location
spec=spec_from_file_location('hodge_reference',here.parent/'hodge_force'/'check.py')
h=module_from_spec(spec)
spec.loader.exec_module(h)
assert not h.raw and len(h.K)==123
L=10**32
modes=[(0,0,1),(0,1,2),(0,1,1)]
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def mul(i,a):return tuple(i*j for j in a)
def norm2(a):return sum(i*i for i in a)
def channels(k,n):
    b=[Counter()for j in range(n+1)]
    for pre in combinations_with_replacement(h.K,n-1):
        e=tuple(sum(i)for i in zip(h.O,*pre))
        last=sub(k,e)
        if last not in h.K or (pre and last<pre[-1]):continue
        w=pre+(last,)
        mass=h.kernel(k,w)**2
        for a in w:mass/=h.q[a]
        mass*=fac(n)
        for j in Counter(w).values():mass/=fac(j)
        for d in range(n+1):
            weight=ceil(mass*L/comb(n,d))
            for cut in combinations(w,d):
                z=tuple(sum(i) for i in zip(h.O,*cut))
                b[d][z]+=weight
    for j in range(1,n):
        assert all(v==b[n-j][sub(k,u)]for u,v in b[j].items())
    a=read('hodge_force/checked')['i_(D-U) H']['by_output_orbit'][str(k)]
    expected=F(a['energy_upper'][n])/a['multiplicity']
    assert abs(F(b[0][h.O]*fac(n),L)-expected)<F('1e-19')
    return b

def costs(k):
    bins={n:channels(k,n)for n in range(1,5)}
    return bound(k,bins)

def bound(k,bins):
    @cache
    def op(n,l,count,j):
        # Unaffected frontier legs have total momentum j*k+mu, normalized
        # by the output sign of this vertex.
        offset=mul(j,k)
        u=max((v for z,v in bins[n][l].items() if norm2(add(offset,z))<=9*count*count),default=0)
        return ceil(root(F(u,L))*10**24)
    def moment(p):
        state=Counter({0:1})
        for step in range(p):
            pos=(step if 2*step<p else step-p)
            nxt=Counter()
            for q,v in state.items():
                for n in range(1,5):
                    for l in range(1+min(n,q)):
                        r=q+n-2*l
                        if r>4*(p-step-1):continue
                        nxt[r]+=v*comb(n,l)*comb(q,l)*fac(l)*op(n,l,q-l,pos)
            state=nxt
        return F(state[0],10**(24*p))
    H={}
    for p in (2,4,6,8,10,12,14,16,18,20,22,24):
        y=moment(p)
        w=ceil(y*10**(24*p))
        b=1<<((w.bit_length()+p-1)//p)
        a=0
        while b-a>1:
            v=(b+a)//2
            if v**p<w:a=v
            else:b=v
        assert (b-1)**p<w<=b**p
        H[p]=F(b,10**24)
    return H

if __name__=='__main__':
    h.verify_projection()
    for k in modes:
        print(k,{p:float(x)for p,x in costs(k).items()},flush=True)
