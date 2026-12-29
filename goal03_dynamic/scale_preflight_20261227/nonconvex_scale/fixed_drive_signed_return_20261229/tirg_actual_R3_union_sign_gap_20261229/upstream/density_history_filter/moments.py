"""Exact integer contraction of the three visible powers. No physical observations."""
import sys,json
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial as fac,comb,prod,isqrt
from itertools import product,combinations
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'hodge_force'))
import check as m
K=list(m.K)
idx={v:i for i,v in enumerate(K)}
fr=10**9
ff=10**8
S=2**63
def ur(x,B=10**24):
    r=isqrt(int(x*B**2))
    return F(r+(r*r<x*B**2),B)
def out(x):
    s=10**18
    k=-((-x.numerator*s)//x.denominator)
    return '%d.%018d'%(k//s,k%s)
def fact(H):return prod(fac(i)for i in Counter(H).values())
def fibers(t,sign):
    # Sorted monomial coefficients for F_t. Tag each choice of contractions.
    D=defaultdict(list)
    def add(W,v):
        H=tuple(sorted(idx[i]for i in W))
        x=v*F(fac(len(H)),fact(H))
        r=ur(x*x/prod(m.q[i]for i in W),fr)*fr
        assert r.denominator==1
        a=int(r)*(1 if x>=0 else -1)
        for j in range(1<<len(H)):
            A=tuple(i for l,i in enumerate(H)if (j>>l)&1)
            h=tuple(i for l,i in enumerate(H)if not((j>>l)&1))
            # Repeat equal tags, counting the slots even at repeated momentum.
            D[A].append((h,a))
    add((t,),m.e1)
    for i,j in m.pairs(t):
        if i>j:continue
        v=F(m.K[i]+m.K[j]-m.K[t],100)-m.b/2
        add((i,j),v if sign==1 else 2*m.g(t,i,j)-v)
    for i in K:
        for j,k in m.pairs(m.sub(t,i)):
            if i<=j<=k:add((i,j,k),-F(1,6))
    return D
def split(D):
    # If h and h' have the same contracted tuple in F_t, the free tuple in the
    # conjugate factor is -h'. Key by total output rank. Upper error in fr^-2.
    groups=defaultdict(list)
    for I,col in D.items():
        c=defaultdict(list)
        for h,x in col:c[len(h)].append((h,x))
        for a,b in product(c,repeat=2):
            groups[a+b].append((fact(I),c[a],c[b]))
    return groups
def arrays(g,d):
    H,X,E=[],[],[]
    for f,U,V in g:
        u,x=zip(*U);v,y=zip(*V)
        x=np.array(x,dtype=np.int64);y=np.array(y,dtype=np.int64)
        assert (int(max(abs(x)))+1)*(int(max(abs(y)))+1)*f<S//2
        X.append((f*x[:,None]*y).ravel())
        E.append((f*(abs(x[:,None])+abs(y))).ravel())
        out0=np.empty((len(u),len(v),d),np.uint8)
        a=len(u[0])
        out0[:,:,:a]=np.asarray(u)[:,None,:]
        out0[:,:,a:]=122-np.asarray(v)
        H.append(out0.reshape(len(u)*len(v),d))
    X=np.concatenate(X);E=np.concatenate(E);H=np.concatenate(H)
    H.sort(axis=1)
    key=np.zeros(len(H),np.int64)
    for j in range(d):key=(key<<7)+H[:,j]
    ii=key.argsort()
    ii0=np.r_[0,np.flatnonzero(np.diff(key[ii]))+1]
    ma=int(np.diff(np.r_[ii0,len(key)]).max())
    scale=fr*fr//ff
    if ma*(int(max(abs(X)))+int(max(E)))+scale>=S:
        assert sum(abs(int(a))+int(b)for a,b in zip(X,E))+scale<S
    XX=np.add.reduceat(X[ii],ii0);EE=np.add.reduceat(E[ii],ii0)
    # Round monomial coefficient in ff^-1 then square.
    assert scale*ff==fr*fr
    V=(abs(XX)+EE+scale-1)//scale
    L=np.maximum(abs(XX)-EE,0)//scale
    return H[ii[ii0]],V,L
def masses(d,H,V,L):
    # M is product of multiplicity factorials.
    M=np.ones(len(H),np.int64);z=M.copy()
    for j in range(1,d):
        z=1+z*(H[:,j]==H[:,j-1])
        M*=z
    assert int(max(V))**2*int(max(M))<S
    w=M*V**2
    # Verify exact sums fit signed 64-bit by Python block sums.
    b=min(1<<15,(S-1)//max(1,int(max(w))))
    total=sum(int(w[i:i+b].sum())for i in range(0,len(w),b))
    assert total*comb(d,d//2)<S
    lower=int((M*L**2).sum())
    p=np.array([i*1024+j*32+k for i,j,k in K],np.int64)[H]
    assert not np.any(p.sum(axis=1))
    B=[]
    for r in range(d//2+1):
        g=np.zeros(22001,np.int64)
        for A in combinations(range(d),r):
            y=p[:,A].sum(axis=1)+11000
            np.add.at(g,y,w)
        assert int(g.sum())==comb(d,r)*total
        assert np.array_equal(g,g[::-1])
        B.append({int(i)-11000:F(int(g[i]),ff**2*fac(d)*comb(d,r))for i in np.flatnonzero(g)})
    return B+B[:(d+1)//2][::-1],F(total,ff**2),F(lower,ff**2)
def walk(B):
    dot={}
    for a,b in product(B,repeat=2):
        for j in range(1+min(a,b)):
            dot[a,b,j]=sum(w*B[b][j].get(x,0)for x,w in B[a][j].items())
    out=Counter()
    for deg in product(B,repeat=4):
        if sum(deg)%2:continue
        a,b,c,d=deg
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j
                m=sum(deg)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                assert l+r+s==d
                mult=prod(fac(h)for h in deg)//prod(fac(h)for h in(i,j,l,m,r,s))
                y=min(dot[a,b,i]*dot[c,d,s],dot[a,c,j]*dot[b,d,r],dot[a,d,l]*dot[b,c,m])
                out[sum(deg)]+=mult*ur(y)
    return sum(out.values())
def check(t,sign):
    D=fibers(t,sign)
    sums=split(D)
    B={};v={};lo=0
    for d,g in sorted(sums.items()):
        H,V,L=arrays(g,d)
        B[d],v[d],w=masses(d,H,V,L)
        lo+=w
    hi=sum(v.values())
    v8=walk(B)
    sig=F(json.loads((base.parent/'density_prefix'/'tail.json').read_bytes())['sigma'])
    price=ur(hi+sig*ur(v8-lo**2))
    return dict(v4_lo=out(lo),v4=out(hi),v8=out(v8),norm4_squared=out(price),ranks={str(i):out(x) for i,x in v.items()})
if __name__=='__main__':
    m.verify_projection()
    data={}
    for sign in [1,-1]:
        vals={}
        for name,t in zip('acd',[(1,0,0),(1,2,0),(-1,-1,0)]):
            vals[name]=check(t,sign)
            print(sign,name,vals[name],flush=True)
        data[str(sign)]=vals
    target=base/'moments.json'
    if '--store' in sys.argv:
        with target.open('x') as g:json.dump(data,g,indent=1);g.write('\n')
    else:assert data==json.loads(target.read_bytes())
