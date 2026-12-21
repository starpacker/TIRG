"""Independent reprice from the raw integer operator and the physical Cartesian modes."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,permutations
from collections import Counter
from functools import cache
from math import lcm,prod,factorial,isqrt,ceil
import sys,struct,gzip,json
place=Path(__file__).resolve().parent
assert __debug__ and sys.byteorder=='little'
D=10**28
G=10**44
X=[k for k in product(range(-3,4),repeat=3)if sum(x*x for x in k)<=9]
ix={p:i for i,p in enumerate(X)}
zero=(0,0,0)
axes=[bytes.maketrans(bytes(range(123)),bytes(ix[tuple(x[i]*s[i]for i in perm)]for x in X))
    for s in product((-1,1),repeat=3)for perm in permutations(range(3))]
q=[1487+4500*sum(x*x for x in k)for k in X]
C=[F(500,j)for j in q]
assert len(q)==123 and q[61]==1487 and len(set(axes))==48
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def read(name):return json.loads((place.parent/(name+'.json')).read_bytes())
def fmt(n):
    s=str(abs(n)).zfill(23)
    return ('-' if n<0 else '')+s[:-22]+'.'+s[-22:]
def up(y):return fmt(ceil(y*10**22))
def down(y):return fmt(y*10**22//1)
def root(y):return F(isqrt(ceil(y*G)-1)+1,10**22)if y else F()
def images(h):return {bytes(sorted(h.translate(a)))for a in axes}
@cache
def shape(h):
    orbit=images(h)
    assert min(orbit)==h and all(sum(X[i][j]for i in h)==0 for j in range(3))
    return prod(factorial(x) for x in Counter(h).values()),len(orbit)
def inputs(full):
    # a=(1,0,0), c=(1,2,0), d=(-1,-1,0); hence a+d=(0,-1,0).
    # Use the physically closed triad and explicitly canonicalize.
    src=((0,-1,0),(1,2,0),(-1,-1,0))
    assert tuple(sum(z[j]for z in src)for j in range(3))==zero
    triad=min(images(bytes(ix[k]for k in src)))
    assert triad.hex()=='06585d'
    t={triad:(-720000*D,)*2}
    if full:
        names={'T0':triad,'Y':b'\x3d','constant':b''}
        for i,k in enumerate(X):
            j='pair'+''.join(map(str,sorted(map(abs,k))))
            names[j]=min(images(bytes([i,122-i])))
        assert len(set(names.values()))==len(names)==13
        raw=read('static_bridge/cert')
        assert set(raw)-set(names)=={'T1','T2','H0','H1','H2','H3','H4'}
        for name,h in names.items():
            y=t.get(h,(0,0))
            t[h]=tuple(y[j]+int(F(a)*D*10**6)for j,a in enumerate(raw[name]))
            assert all((F(a)*D*10**6).denominator==1 for a in raw[name])
    return t
@cache
def operator():
    raw=gzip.decompress((place.parent/'density_patch/operator.gz').read_bytes())
    off=8+int.from_bytes(raw[:8],'little')
    B,words,tab=json.loads(raw[8:off])
    H=list(map(bytes.fromhex,words))
    assert sorted(set(H),key=lambda a:(len(a),a))==H
    assert Counter(map(len,H))=={0:1,1:1,2:10,3:54,4:782,5:10745}
    ptr=memoryview(raw)[off:off+len(H)*4].cast('I')
    off+=len(H)*4
    n=ptr[-1]
    assert n==2509761 and ptr[0]==0 and len(raw)==off+6*n
    rows=memoryview(raw)[off:off+2*n].cast('H')
    idx=memoryview(raw)[off+2*n:].cast('I')
    return B,H,tab,ptr,rows,idx
beta=F(103,125)
bias=-beta-beta**3/6+sum((F(9,50)*dot(x,x)-beta/2)*v for x,v in zip(X,C))
linear=F(1487,500)-1-beta**2/2-sum(C)/2
@cache
def constant(h):
    if len(h)>4:return F()
    y=F()
    for i in range(len(h)):
        h0=h[:i]+h[i+1:]
        a=tuple(X[j]for j in h0)
        f=(bias if not a else linear if len(a)==1 else -F(9,50)*dot(*a)-beta/2 if len(a)==2 else -F(1,6))
        y+=f*factorial(len(a))*prod(C[j]for j in h0)
    return y
representatives={min(g[i]for g in axes)for i in range(123)}
@cache
def channels(r,Q):
    # Enumerate ordered input tuples directly. Keep both directional types at |k|^2=9.
    cases=[]
    for i in representatives:
        if q[i]!=Q:continue
        d=Counter()
        for old in product(range(123),repeat=r-1):
            missing=tuple(X[i][a]-sum(X[j][a]for j in old)for a in range(3))
            if missing not in ix:continue
            u=old+(ix[missing],)
            b=-F(1,6)if r==3 else -F(9,50)*dot(X[u[0]],X[u[1]])-beta/2
            d[sum(q[j]for j in u)]+=b*b*prod(C[j]for j in u)
        cases.append(d)
    assert len(cases)==(2 if Q==41987 else 1)
    return cases
@cache
def column(Q,rate,r):
    return max(sum(ceil(G*y*Q/(rate-Q+t))for t,y in d.items())for d in channels(r,Q))
def certify(case):
    B,H,tab,ptr,rows,idx=operator()
    spec=json.loads(gzip.decompress((place.parent/'density_triad'/(case+'.gz')).read_bytes()))
    x={bytes.fromhex(h):v for h,v in spec}
    assert len(spec)==len(x)==11592 and set(x)==set(H[1:])
    v=[0]*len(H);hcost=Counter()
    for i,h in enumerate(H[1:]):
        out0=0
        for j in range(ptr[i],ptr[i+1]):
            coeff=tab[idx[j]]
            v[rows[j]]+=x[h]*coeff
            if rows[j]==0:out0+=coeff
        assert constant(h)*B==out0
        n=len(h)
        if n<4:continue
        m,o=shape(h)
        rate=sum(q[j]for j in h)
        for r in range(7-n,4):
            op=sum(column(q[j],rate,r)for j in h)
            d=n-1+r
            num=op*x[h]**2*m*500**n*factorial(d)
            den=D**2*o*prod(q[j]for j in h)*factorial(n-1)
            hcost[n,d]+=-((-num)//den)
    src=inputs(case=='combined')
    assert set(src)<=set(H)
    low=0
    for y,h in zip(v,H):
        a,b=src.get(h,(0,0))
        lo,hi=a+y//B,b+ceil(F(y,B))
        if not h:center=down(F(lo,D)),up(F(hi,D));continue
        m,o=shape(h)
        num=m*G*max(lo*lo,hi*hi)*500**(len(h)+1)
        den=o*prod(q[i]for i in h)*sum(q[i]for i in h)*D**2
        low+=-((-num)//den)
    j=root(F(low,G))
    z={p:root(F(v,G))for p,v in hcost.items()}
    norm=root(j*j+(z[4,6]+z[5,6])**2+z[5,7]**2)
    d=dict(inputs=len(src),increment_center=list(center),increment_residual=up(j),
           raising={str(t):up(p)for t,p in z.items()},negative=up(norm))
    assert d==read('density_triad/solve')[case]
    E=F(read('density_outer/combined')['normalization']['energy'])
    L=norm*root(E)
    return dict(**d,stationary=[down(F(center[0])-L),up(F(center[1])+L)])
if __name__=='__main__':
    a={z:certify(z)for z in ('curvature','combined')}
    print(json.dumps(a,indent=1))
    path=place/'audit.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(a,f,indent=1);f.write('\n')
    else:assert json.loads(path.read_bytes())==a
