"""Fixed oriented amplitudes of F_0 and G_0: direct covariance and four Wick vertices."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_phase_time'))
from transfer import *
from itertools import combinations
from math import comb
from collections import defaultdict
idx={k:i for i,k in enumerate(K)}
a,c,d=(modes[i]for i in 'acd')
X=(c,);Y=(a,d,d)
def bins(Z,n=29):
    mass=Counter()
    for H,y in Z.items():
        d=len(H)
        assert sum(sum(v[j]for v in H)**2 for j in range(3))==5
        x=y*y*prod(fac(i)for i in Counter(H).values())/prod(q[k]for k in H)
        mass[d]+=x
    out={}
    for d in mass:
        g=[Counter()for _ in range(d+1)]
        for H,y in Z.items():
            if len(H)!=d or not y:continue
            w=y*y*prod(fac(i)for i in Counter(H).values())/prod(q[k]for k in H)
            z=ceil(10**n*w)
            c=[k[0]*1024+k[1]*32+k[2]for k in H]
            for j in range(d+1):
                for A in combinations(c,j):g[j][sum(A)]+=z
        out[d]=[{k:F(z,10**n*fac(d)*comb(d,j))for k,z in row.items()}for j,row in enumerate(g)]
    return mass,out
def walk(B):
    C={}
    for a,b in product(B,repeat=2):
        for sign in (-1,1):
            for i in range(min(a,b)+1):
                C[a,b,i,sign]=sum(x*B[b][i].get(sign*p,0)for p,x in B[a][i].items())
    H=Counter()
    for d0 in product(B,repeat=4):
        if sum(d0)%2:continue
        a,b,c,d=d0
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j
                m=sum(d0)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                # Vertex signs +,+,-,-.
                z=min(C[a,b,i,-1]*C[c,d,s,-1],C[a,c,j,1]*C[b,d,r,1],C[a,d,l,1]*C[b,c,m,1])
                count=prod(fac(t) for t in d0)//prod(fac(t)for t in (i,j,l,m,r,s))
                H[sum(d0)]+=count*sq(z)
    return sum(H.values())
def value(Z):
    M,B=bins(Z)
    v=walk(B)
    m=sum(M.values())
    assert m==cov(Z)
    price=sq(m+sigma*sq(v-m*m))
    return dict(words=len(Z),mom2=fmt(m),gamma=fmt(sq(m)),mom4=fmt(v),mu=fmt(price),degree={str(k):fmt(v)for k,v in M.items()})
def run():
    return {key:value(marked(W,-1)) for key,W in [('F0',X),('G0',Y)]}
if __name__=='__main__':
    out=run();print(json.dumps(out,indent=1))
    f=base/'direct.json'
    if '--write' in sys.argv:
        with f.open('x',encoding='ascii')as fp:json.dump(out,fp,indent=2);fp.write('\n')
    else:assert out==json.loads(f.read_bytes())
