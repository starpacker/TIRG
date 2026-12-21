"""Exact signed high-uniform projections for the original seven/eight source."""
from atoms import *
from functools import cache
from collections import defaultdict
from independent import up,root
Z=61
masks=[]
for x in range(123):
    val=min(g[x]for g in swap)
    masks.append((val,frozenset(g for g in swap if g[x]==val)))
def collapse(H):
    p=min(masks[x][0]for x in H)
    A=set().union(*(masks[x][1]for x in H if masks[x][0]==p))
    return min(bytes(sorted(H.translate(g)))for g in A)
def orbit(H):
    val=min(masks[x][0]for x in H)
    assert val==H[0]
    G=set().union(*(masks[x][1]for x in H if masks[x][0]==val))
    n=sum(bytes(sorted(H.translate(g)))==H for g in G)
    assert 48%n==0
    return 48//n
@cache
def splits(x):
    assert x!=Z
    out=[]
    for i,a in enumerate(modes):
        j=num.get(plus(modes[x],opp(a)),-1)
        if i==Z or j==Z or i>j:continue
        out.append((bytes((i,j)),3 if i==j else 6))
    return out
def select(work,n):
    H=[]
    seen=0
    digest=hashlib.sha256()
    with (work/f'source{n}').open('rb')as f:
        while b:=f.read(8192*24):
            digest.update(b)
            for u,r in struct.iter_unpack('<8s16s',b):
                v=u[:n]
                cnt=v.count(Z)
                seen+=1
                assert cnt<=2
                if cnt:H.append((v,int.from_bytes(r,'little',signed=True)))
    p=read('density_middle/sources')[n-6]
    assert digest.hexdigest()==p['sha256']and p['count']==seen
    return H
def norm(W):
    # (symmetric) input x +/- 1 centered at the true lower integer +1.
    grid=10**48
    lo=hi=0
    q=[int(500*Q[x])for x in modes]
    for H,(mid,e)in W.items():
        n=len(H)
        num=prod(factorial(j)for j in Counter(H).values())*500**(n+1)*grid
        den=orbit(H)*(6*10**18)**2*prod(q[i]for i in H)*sum(q[i]for i in H)
        lo+=max(abs(mid)-e,0)**2*num//den
        hi+=-(-(abs(mid)+e)**2*num//den)
    return dict(count=len(W),lower_int=lo,upper_int=hi)
def fmt(x):
    v=str(x).zfill(25)
    return v[:-24]+'.'+v[-24:]
def report(d):
    return dict(terms=d['count'],lower=fmt(isqrt(d['lower_int'])),upper=fmt(isqrt(d['upper_int'])+1))
def run(work,n):
    terms=select(work,n)
    W={3:defaultdict(lambda:[0,0]),4:defaultdict(lambda:[0,0])}
    directed=0
    def push(j,U,b,z):
        w=W[j][U];w[0]-=b*z;w[1]+=b
    for H,x in terms:
        j=H.count(Z)
        U=bytes(sorted(H+bytes((Z,Z))))
        push(j+2,U,(n-j)*3+j,x+1)
        if j==2:
            for a,m in Counter(H).items():
                if a==Z:continue
                V=H.replace(bytes((a,)),b'',1)+bytes((Z,))
                for B,k in splits(a):
                    push(3,collapse(V+B),k*m,x+1)
                    directed+=1
    A=norm(W[3]);B=norm(W[4])
    return dict(inputs=len(terms),split_terms=directed,three=report(A),four=report(B),
       joint=report({k:A[k]+B[k]for k in A}))
if __name__=='__main__':
    work=Path(sys.argv[1])
    d={}
    for n in [7,8]:
        d[str(n)]=run(work,n)
        print(n,d[str(n)],flush=True)
    dump(d,'peaks.json')
