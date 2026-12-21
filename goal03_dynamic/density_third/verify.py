"""Selected inverse equations, ordered old contractions, rational Wick denominators."""
from third import *
from itertools import combinations,combinations_with_replacement
from math import comb,lcm
from functools import cache
D=lcm(6,500,c.S.lin.denominator,c.S.bias.denominator)*lcm(*c.q)**3
scale=10**44
def charge(A,T):
    n=len(A)-1+len(T)
    y=0
    for i in range(len(A)):
        old=A[:i]+A[i+1:]
        new=tuple(122-x for x in old)+T
        if n==0:b=c.S.bias
        elif n==1:b=c.S.lin
        elif n==2:
            j,k=(c.X[t]for t in new)
            b=F(-90*sum(u*v for u,v in zip(j,k))-206,500)
        else:assert n==3;b=F(-1,6)
        den=b.denominator*prod(c.q[k]for k in old)
        assert D%den==0
        y+=D//den*b.numerator*500**len(old)
    return y*factorial(n)//c.mul(T)
@cache
def candidate(a,p):
    words=[]
    for first in combinations_with_replacement(range(123),a-1):
        k=c.ix.get(p-sum(c.w[t]for t in first),-1)
        if k>=0 and (not first or k>=first[-1]):words.append(bytes(first+(k,)))
    return words
def inverse(J):
    C=Counter()
    for a in range(1,5):
        k=a+len(J)-6
        if k<0 or a+k>4:continue
        for T in set(combinations(J,k)):
            W=J
            for t in T:W=W.replace(bytes([t]),b'',1)
            for A in candidate(a,sum(c.w[t]for t in T)):
                H=W+A
                n=prod(comb(H.count(t),r)for t,r in Counter(A).items())
                C[c.canon(H)]+=n*charge(A,T)
    return C
def select(w):
    out={}
    def add(H,l,r,q):
        a=l*(scale//q);b=r*(scale//q)
        d=len(H)
        if d not in out or max(abs(a),abs(b))>max(map(abs,out[d][1:])):out[d]=(H,a,b)
        if H==bytes([61])*d:out[-d]=(H,a,b)
    low=gzip.decompress((third/'returned.json.gz').read_bytes())
    assert digest(low)==json.loads((third/'returned.json').read_bytes())['sha256']
    for h,l,r in json.loads(low):add(bytes.fromhex(h),l,r,10**28)
    R=gzip.decompress((third/'residual.gz').read_bytes())
    assert digest(R)==json.loads((third/'checked.json').read_bytes())['residual_sha256']
    for H,X,e,k in fmt.iter_unpack(R):
        z=toint(X);add(H,z-e,z+e,S)
    h=hashlib.sha256()
    with (w/'aug7').open('rb')as f:
        while raw:=f.read(40*50000):
            h.update(raw)
            for J,X,e,k in row7.iter_unpack(raw):
                z=toint(X);add(J,z-e,z+e,S)
    assert h.hexdigest()==json.loads((third/'rise.json').read_bytes())['sha256']
    assert set(map(abs,out))==set(range(2,8))and len(out)==12
    return {H:(a,b)for H,a,b in out.values()}
def run_verify(w):
    X=read_trial()
    G,_=sourceG()
    out=select(w)
    result={}
    for J,(a,b) in sorted(out.items()):
        v=scale//S
        C=inverse(J)
        l=r=0
        if len(J)==6:
            z,e=G[J]
            l=(z-X[J]-e)*v;r=(z-X[J]+e)*v
        for H,m in C.items():
            d=D*c.rate(H)*c.orbit(H)
            n=m*X[H]*c.orbit(J)*500*v
            l+=n//d;r+=-((-n)//d)
        assert a<=l<=r<=b,(J,a,b,l,r)
        result[J.hex()]=dict(sources=len(C),outer=[a,b],direct=[l,r])
    return dict(scale=scale,rows=result)
if __name__=='__main__':receipt('inverse',run_verify(Path(sys.argv[1])))
