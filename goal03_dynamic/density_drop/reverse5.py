"""Independent fifth-order test. Reverse the output word all the way to individual source suffixes."""
import summarize as sm
from summarize import d,q,F,src,json,prod
from math import factorial,comb
from itertools import combinations
from functools import lru_cache
from collections import Counter
S=48*10**55

@lru_cache(100000)
def canonical(B):return q.canon(B)
@lru_cache(40000)
def orbit(H):return q.orbit(H)
@lru_cache(50000)
def weight(x,C,k):
    rows=q.vertex(x,C,k)
    assert len(rows)==1
    return rows[0]
def split(H,k):
    for positions in combinations(range(len(H)),k):
        A=bytes(H[i] for i in positions)
        B=bytes(x for j,x in enumerate(H) if j not in positions)
        yield A,B
def load(n):
    if n==6:
        with d.gzip.open(d.base.parent/'density_six'/'words6.json.gz','rt') as f:
            return {bytes.fromhex(H):(int(x.replace('.',''))*10**24,int(y.replace('.',''))*10**24)
                    for old,H,x,y in json.load(f) if not old}
    return {(B,t):(x,y) for B,t,x,y in src.load_terms(n)}
def lookup(H,source):
    n=len(H)
    if n==6:
        x=canonical(H)
        a,b=source.get(x,(0,0))
        m=48//orbit(x)
        return a*m,b*m
    if H.count(q.Z)>2:return 0,0
    a=b=0
    for r in ((2,3) if n==7 else (3,)):
        for U,B in set(split(H,r)):
            B=canonical(B)
            s=source.get((B,q.rate(U)))
            if s is None:continue
            m=(48//orbit(B))*(factorial(r)//q.mul(U))
            a+=s[0]*m
            b+=s[1]*m
    return a,b
def check(T,n,source):
    lo=hi=F()
    hits=Counter()
    for k in range(1+int(n<8)):
        a=n-5+k
        for V in ({bytes([x])for x in T} if k else (b'',)):
            Y=T.replace(V,b'',1)if k else T
            p=sum(q.w[v]for v in V)
            for A,_ in q.replacement(p,a):
                H=bytes(sorted(Y+A))
                u,v=lookup(H,source)
                if u==v==0:continue
                hits[k]+=1
                count=prod(comb(H.count(i),A.count(i))for i in set(A))
                w=0
                for x in A:
                    h,r=weight(x,A.replace(bytes([x]),b'',1),k)
                    assert h==V
                    w+=r
                c=count*w
                lo+=F(min(c*u,c*v),q.rate(H))
                hi+=F(max(c*u,c*v),q.rate(H))
    scale=F(500*orbit(T),S*q.B)
    return lo*scale,hi*scale,dict(hits)

def run():
    out=[]
    for n in (6,7,8):
        source=load(n)
        data=sm.parse_layer(str(n))
        bins={}
        for H,(a,b) in data.items():
            if len(H)!=5:continue
            v=sm.price(H,a,b)['hhi']
            z=H.count(q.Z)
            if z not in bins or bins[z][0]<v:bins[z]=(v,H,a,b)
        for z,(v,T,a,b) in sorted(bins.items()):
            x,y,hits=check(T,n,source)
            assert x<=y and max(x,F(a,10**40))<=min(y,F(b,10**40))
            out.append(dict(source=n,word=T.hex(),zeros=z,visits=hits,
                interval=[src.s.end(x,False,40),src.s.end(y,True,40)]))
            print(out[-1],file=d.sys.stderr,flush=True)
    return dict(scope='maximum inverse-Sobolev contribution among fifth-order targets in each nonempty zero stratum',
                physical_units=True,all_intersect=True,rows=out)
if __name__=='__main__':print(json.dumps(run(),indent=1))
