"""A joint-coupling transfer of the two stationary Hodge-force norms.

Run after check.py from this directory or the repository root.
The only non-rational operations in the bounds are positive binary64 products,
rounded up one ulp before an integer histogram. No fitted data or new draws.
"""
import json
import os
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import factorial as fac, comb, ceil
from pathlib import Path

for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
import check as c

here=Path(__file__).resolve().parent
grid=10**17
root_scale=10**26
J={2:F('.086788'),4:F('.0056003'),6:F('.008664'),8:F('.188755')}
S={2:F('.24681')**2+J[2]/9,4:F('.0100941'),6:F('.4762')**6,8:F('.7532')**8}
parameters={(1,0):(0,'15'),(1,1):(2,'.25'),(1,2):(2,'.25'),(1,3):(2,'.1'),
            (2,0):(0,'.4'),(2,1):(14,'.08'),(2,2):(6,'.08'),
            (3,0):(0,'.1'),(3,1):(20,'.1'),(4,0):(0,'.1')}


def check_costs():
    values=json.loads((here.parent/'weighted'/'moments.json').read_text(encoding='utf8'))['costs']
    radii=json.loads((here.parent/'ten'/'radii.json').read_text(encoding='utf8'),parse_float=F)['W']
    for p in (4,6,8):
        assert F(values['gradient'][str(p)])<=J[p]
        if p==4:
            assert F(values['field'][str(p)])<=S[p]
        else:
            assert F(radii[str(p)])**p<=S[p]


def root(x,k):
    if k==1:
        return x
    assert x>=0 and k>=2
    n=ceil(x*root_scale**k)
    a,b=0,1<<((n.bit_length()+k-1)//k)
    while a+1<b:
        m=(a+b)//2
        if m**k<n:
            a=m
        else:
            b=m
    assert b**k>=n
    return F(b,root_scale)


def power(x,r):
    return root(x**r.numerator,r.denominator)


def show(x):
    v=ceil(x*10**13)
    return str(v//10**13)+'.'+str(v%10**13).zfill(13)


def up(a):
    return np.nextafter(a,np.inf)


@lru_cache(None)
def upper(x):
    a=float(up(float(x)))
    assert F(a)>=x>=0
    return a


# Signed integer momenta are encoded without aliasing for sums of at most four legs.
ball=list(c.K)
modes=np.array([c.K[k] for k in ball],dtype=np.int64)
base=29
codes=np.array(ball,dtype=np.int64)@np.array([base**2,base,1],dtype=np.int64)
idx=np.full(base**3,-1,np.int64)
idx[codes]=np.arange(len(ball))
def orbit(k):
    return tuple(sorted(map(abs,k)))


# For all signed sums with components in [-12,12], the code modulo 29^3
# identifies the triple. Build the table by forward encoding only.
from itertools import product
box=list(product(range(-12,13),repeat=3))
multiplicity=Counter(map(orbit,box))
keys=sorted(multiplicity)
key_id={k:i for i,k in enumerate(keys)}
orbits=np.full(base**3,-1,np.int64)
addresses=np.array(box,dtype=np.int64)@np.array([base**2,base,1],dtype=np.int64)
assert len(np.unique(addresses%base**3))==len(box)
orbits[addresses]=np.array([key_id[orbit(k)] for k in box])
counts=[multiplicity[k] for k in keys]


def channels(n):
    rows=[]
    short=np.array(list(combinations_with_replacement(range(123),n-1)),np.int64)
    for k,weight in sorted(Counter(map(orbit,ball)).items()):
        out=ball.index(k)
        last=idx[codes[out]-codes[short].sum(1)]
        keep=(last>=short[:,-1]) if n>1 else (last>=0)
        legs=np.column_stack([short[keep],last[keep]])
        order=np.ones(len(legs),np.int64)
        for i in range(1,n):
            order*=1+(legs[:,:i]==legs[:,i:i+1]).sum(1)
        mul=weight*(fac(n)//order)
        mass=np.array([upper(c.kernel(k,tuple(ball[i] for i in row))**2) for row in legs])
        rows.append((legs,np.full(len(legs),out,np.int64),up(mass*mul)))
    return tuple(np.concatenate(v,axis=0) for v in zip(*rows))


def schedule(j,m):
    r,s=parameters[j,m]
    e=F(s)
    alpha=F(r-1,r) if r else F(1)
    p=2*j/alpha
    lo=(p//2)*2
    t=(p-lo)/2
    def interp(d):
        if t==0:
            return d[lo]
        return power(d[lo],1-t)*power(d[lo+2],t)
    value=power(interp(J)+e*interp(S),alpha)
    return r,e,alpha,value


@lru_cache(None)
def inv_weight(d,e,a):
    return np.array([upper(power(e+F(i,d),-a)) for i in range(81*d+1)])


inv_q=np.array([upper(1/c.q[k]) for k in ball])


def histogram(j,m,data):
    ids,out,mass=data
    n=j+m
    r,e,alpha,R=schedule(j,m)
    split={(3,1):2,(4,0):3}.get((j,m),j)
    bins=np.zeros((2+m,len(keys)),np.int64)
    total=0
    for w in combinations(range(n),j):
        gs=tuple(x for x in range(n) if x not in w)
        # n! / multiplicity already included.  Sum rather than average over w.
        val0=up(mass*upper(R*comb(n,j)*fac(m)/comb(j,split)))
        for x in gs:
            val0=up(val0*inv_q[ids[:,x]])
        for a in combinations(w,split):
            b=tuple(x for x in w if x not in a)
            val=val0
            for side in (a,b):
                d=len(side)
                if d:
                    kg=modes[ids[:,side]].sum(1)
                    val=up(val*inv_weight(d,e,alpha*d/j)[kg])
            # Round up before any summation. The Python-int total proves that
            # none of the signed 64-bit accumulator bins can overflow.
            def accum(i,ix,v):
                encoded=orbits[ix]
                assert encoded.min()>=0 and np.all(v>=0)
                z=up(v*grid)
                assert z.max()<2**62
                u=np.ceil(z).astype(np.int64)
                subtotal=sum(map(int,u))
                assert int(bins[i].sum())+subtotal<2**62
                np.add.at(bins[i],encoded,u)
                return subtotal
            p=codes[ids[:,a]].sum(1)
            q=codes[out]-codes[ids[:,b]].sum(1)
            total+=accum(0,p,val)
            accum(1,q,val)
            for t in range(1,m+1):
                for s in combinations(gs,t):
                    accum(1+t,codes[ids[:,s]].sum(1),up(val*upper(F(1,comb(m,t)))))
    assert total==bins[0].sum()==bins[1].sum()
    return [[F(int(x),grid) for x in row] for row in bins]


def max_block(v):
    return max(x/n for x,n in zip(v,counts))


def purity(v):
    return sum(x*x/n for x,n in zip(v,counts))


def linear_moment(v,r):
    # E (sum lambda_i G_i^2)^r for independent real standard Gaussians.
    scales=[(x/n,n) for x,n in zip(v,counts) if x]
    traces=[sum(n*w**i for w,n in scales) for i in range(r+1)]
    moments=[F(1)]
    for t in range(1,r+1):
        moments.append(sum(2**(i-1)*(fac(t-1)//fac(t-i))*traces[i]*moments[t-i]
                           for i in range(1,t+1)))
    return moments[-1]


def wick_moment(g,r):
    """Constant coefficient in (sum g_t He_{2t})^r by the exact product rule."""
    coeff=[F(1)]
    for _ in range(r):
        z=[F()]*(len(coeff)+len(g)-1)
        for i,u in enumerate(coeff):
            for j,w in enumerate(g):
                for l in range(min(2*i,2*j)+1):
                    z[i+j-l]+=u*w*comb(2*i,l)*comb(2*j,l)*fac(l)
        coeff=z
    return coeff[0]


def price(j,m,data):
    a,b,*z=histogram(j,m,data)
    r,e,alpha,R=schedule(j,m)
    scale=max(max_block(a),max_block(b))
    fee={'r':r,'epsilon':str(e),'weighted_total':show(sum(a)),
         'largest_left':show(max_block(a)),'largest_right':show(max_block(b))}
    if not m:
        cost=root(max_block(a),2)
    elif (j,m)==(3,1):
        cost=root(fac(2*r)//(2**r*fac(r))*scale**(r-1)*sum(a),2*r)
    elif m==1:
        cost=root(linear_moment(z[0],r),2*r)
    else:
        g=[sum(a)]+[root(purity(v),2)*comb(m,t)**2*fac(m-t)/fac(m)
                    for t,v in enumerate(z,1)]
        fee['Hermite_upper']=list(map(show,g))
        cost=root(wick_moment(g,r),2*r)
    fee['norm_upper']=show(cost)
    return fee


def report():
    assert __debug__ and float(grid)==grid
    check_costs()
    src=json.loads((here/'checked.json').read_text(encoding='utf8'))
    output={k:{'gamma':src[k]['norm_interval'][1],'terms':{}} for k in src}
    shape={}
    for n in range(1,5):
        for raw,k in enumerate(src):
            c.raw=bool(raw)
            c.linear.cache_clear()
            if not raw or n in (1,3):
                data=channels(n)
                shape[n]=len(data[0])
                block={f'{j},{n-j}':price(j,n-j,data) for j in range(1,n+1)}
            output[k]['terms'].update(block)
    for row in output.values():
        u=F(row['gamma'])+sum(F(u['norm_upper']) for u in row['terms'].values())
        row['physical_norm_upper']=show(u)
        assert u<F('.5')
    return dict(representative_multisets=shape,assumptions='shared displacement costs from weighted and ten',
                results=output)


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
