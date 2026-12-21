"""A low-order response solve independent of all previous high-order columns."""
import patch_low as pl
from patch_low import c,s,F,Counter,prod,gzip,json,sys,here,grid,G,root,up,down,ceil
from itertools import combinations
from math import factorial
from functools import cache
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import gmres

def column(H):
    # Integer numerator in units of 1/c.B. Restrict only on output rank.
    col=Counter({H:-c.rate(H)*(c.B//500)})
    for x,n in Counter(H).items():
        rest=H.replace(bytes([x]),b'',1)
        for b in range(min(3,len(rest))+1):
            for C,k in Counter(bytes(rest[i]for i in z) for z in combinations(range(len(rest)),b)).items():
                A=rest
                for y in C:A=A.replace(bytes([y]),b'',1)
                for r in range(1+min(3-b,5-len(A))):
                    for U,y in c.vertex(x,C,r):
                        if y:col[c.canon(A+U)]+=n*k*y
    return col

def keys():
    h=sorted(pl.frozen_values(),key=lambda x:(len(x),x))
    assert h[0]==b'' and len(h)==11593 and all(c.canon(z)==z and c.mom(z)==c.zero for z in h)
    return h
def generator(cols):
    index={h:i for i,h in enumerate(cols)}
    for h in cols[1:]:
        yield [(index[H],y)for H,y in column(h).items()if y]
def solve(cols,matrix,increment):
    # Variables are the x_H multiplying L U_H. Normalize by the OU diagonal
    # and the unshifted L2 Gaussian norms for the numerical trial only.
    idx=np.array([v for row in matrix for v,k in row],np.int32)
    coef=np.array([k/c.B for row in matrix for v,k in row])
    ptr=np.cumsum([0]+[len(row)for row in matrix])
    X=csc_matrix((coef,idx,ptr),shape=(len(cols),len(cols)-1))
    w=np.array([(c.mul(H)*500**len(H)/(c.orbit(H)*prod(c.q[i] for i in H)))**.5 for H in cols[1:]])
    q=np.array([c.rate(h)/500. for h in cols[1:]])
    b=np.array([sum(increment.get(h,(0,0)))/(2*grid) for h in cols[1:]])
    A=(-X[1:]).multiply(w[:,None]).multiply((1/(w*q))[None,:]).tocsr()
    y,info=gmres(A,w*b,rtol=1e-12,atol=0.,restart=25,maxiter=10)
    assert info==0
    return {h:round(float(u)*grid) for h,u in zip(cols[1:],y/(w*q))}

@cache
def orbit_representatives(rate):
    return sorted({c.canon(bytes([x]))[0] for x in range(123) if c.q[x]==rate})
@cache
def collisions(i,r):
    out=Counter()
    for U,m in c.replacement(c.w[i],r):
        t=c.rate(U)
        b=F(-1,6) if r==3 else F(t-c.q[i]-22087,50000)
        out[t]+=b*b*m*F(500**r,prod(c.q[j]for j in U))
    return out
@cache
def raising(l,q0,r):
    return max(sum(ceil(G*x*q0/(l-q0+t))for t,x in collisions(i,r).items())
            for i in orbit_representatives(q0))
def high(x):
    costs=Counter()
    for H,z in x.items():
        if not z or len(H)<4:continue
        n=len(H)
        den=grid**2*c.orbit(H)*prod(c.q[i]for i in H)*factorial(n)
        num=n*z*z*c.mul(H)*500**n
        l=c.rate(H)
        for r in range(7-n,4):
            m=n+r-1
            t=sum(raising(l,c.q[i],r)for i in H)
            costs[n,m]+=-((-num*factorial(m)*t)//den)
    return {k:root(F(v,G))for k,v in costs.items()}
def price(cols,matrix,increment,x):
    # Rebuild the complete projected residual with integer arithmetic.
    assert set(x)==set(cols[1:]) and increment.keys()<=set(cols)
    raw=[0]*len(cols)
    for H,row in zip(cols[1:],matrix):
        for i,z in row:raw[i]+=x[H]*z
    residual={}
    for H,r in zip(cols,raw):
        a,b=increment.get(H,(0,0))
        assert a<=b
        residual[H]=a+r//c.B,b-((-r)//c.B)
    energy=F(s.read('density_high/summary')['bands']['144']['energy'])
    low=pl.full(residual)[0]
    rates=high(x)
    changes=Counter()
    for (n,m),v in rates.items():changes[m]+=v
    old=s.read('density_lowplan/checked')['negative_squared']
    large=sum((root(F(v))+changes[int(j)])**2 for j,v in old.items()if int(j)>5)
    h=root(large+F(low['negative_low'])**2)
    neg=Counter()
    for H,(a,b) in residual.items():
        if not H:continue
        num=max(a*a,b*b)*G*c.mul(H)*500**(len(H)+1)
        den=grid**2*c.orbit(H)*prod(c.q[i]for i in H)*c.rate(H)
        neg[len(H)]+=-((-num)//den)
    return dict(inputs=len(increment),control_columns=len(x),retained_entries=sum(len(row)for row in matrix),
        increment_center=[down(F(residual[b''][0],grid)),up(F(residual[b''][1],grid))],
        increment_residual=up(root(F(sum(neg.values()),G))),
        raising={str(k):up(y)for k,y in rates.items()},combined_center=low['center'],
        combined_negative_upper=up(h),energy_fee=up(root(energy)*h),
        extra_high_fee_alone=up(root(energy)*root(sum(v*v for v in changes.values())))),residual

def iterate(increment,trial=None):
    cols=keys()
    matrix=list(generator(cols))
    x=solve(cols,matrix,increment) if trial is None else trial
    stats,residual=price(cols,matrix,increment,x)
    return stats,residual,x
def compress(path,rows,write=False):
    data=[[h.hex(),v]for h,v in sorted(rows.items())]
    if write and not path.exists():
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
    assert path.exists() and json.loads(gzip.decompress(path.read_bytes()))==json.loads(json.dumps(data))
if __name__=='__main__':
    change=pl.source(here.parent/'density_seven_low'/'returned.json.gz')
    file=here/'control.json.gz'
    write='--write'in sys.argv
    trial=None if write else {bytes.fromhex(h):x for h,x in json.loads(gzip.decompress(file.read_bytes()))}
    stats,inc,x=iterate(change,trial)
    compress(file,x,write)
    compress(here/'increment.json.gz',inc,write)
    print(json.dumps(stats,indent=1))
