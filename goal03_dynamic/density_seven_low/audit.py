"""Independent lower-rank adjoint test, recovering source words from selected outputs."""
from project import *
from itertools import combinations_with_replacement
from functools import cache
from math import comb
def rows():
    raw=gzip.decompress((here/'returned.json.gz').read_bytes())
    d=json.loads((here/'checked.json').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==d['sha256']and d['scale']==grid
    out={bytes.fromhex(h):(a,b)for h,a,b in json.loads(raw)}
    assert len(out)==11581 and analyze(out)==d['projection']
    return out
def selected(out):
    top={}
    for H,(l,r)in out.items():
        assert len(H)in (3,4,5)and q.canon(H)==H and q.mom(H)==q.zero
        n=len(H)
        score=F(max(l*l,r*r)*q.mul(H)*500**(n+1),q.orbit(H)*q.rate(H)*prod(q.q[i]for i in H))
        if n not in top or top[n][0]<score:top[n]=(score,H)
    return sorted({H for _,H in top.values()}|{bytes([61])*i for i in (3,4,5)})
@cache
def closed(r):
    assert r in (2,3,4)
    out=[]
    for u in combinations_with_replacement(range(123),r-1):
        v=q.ix.get(-sum(q.w[i]for i in u),-1)
        if v>=u[-1]:out.append(bytes(u+(v,)))
    assert len(out)=={2:62,3:1178,4:25491}[r]
    return out
@cache
def generator(A,t):
    # t = -1 if there is no new leg. All other force inputs
    # are paired with the remaining old legs in A.
    y=0
    for k in range(len(A)):
        C=A[:k]+A[k+1:]
        raw=q.vertex(A[k],tuple(C),int(t>=0))
        assert len(raw)==1 and raw[0][0]==(b''if t<0 else bytes([t]))
        y+=raw[0][1]
    return y
def inverse(J):
    targets=Counter()
    def add(H,A,t):
        n=Counter(H)
        count=prod(comb(n[k],v)for k,v in Counter(A).items())
        targets[q.canon(H)]+=count*generator(A,t)
    for v in closed(7-len(J)):add(J+v,v,-1)
    if len(J)==5:
        for t in set(J):
            B=J.replace(bytes([t]),b'',1)
            for v,m in q.replacement(q.w[t],3):add(B+v,v,t)
    return targets
def run(work):
    out=rows()
    raw,ans=roots(work)
    inv={J:inverse(J)for J in selected(out)}
    need={H for U in inv.values()for H in U}
    source={}
    for i in range(0,len(raw),40):
        H=raw[i:i+7]
        if H in need:
            assert H not in source
            source[H]=int.from_bytes(ans[i:i+16],'little',signed=True)
    assert source.keys()==need
    result={}
    for J,tr in inv.items():
        lo=hi=0
        r=10**18
        for H,force in tr.items():
            assert q.canon(H)==H and q.mom(H)==q.zero
            num=force*source[H]*q.orbit(J)*500*10**10*r
            den=q.orbit(H)*q.rate(H)*q.B
            lo+=num//den
            hi+=-((-num)//den)
        a,b=out[J]
        assert a*r<=lo<=hi<=b*r,(J.hex(),lo,hi,a*r,b*r)
        result[J.hex()]=dict(inputs=len(tr),native=[a,b],independent=[lo,hi])
    return dict(inputs=len(need),scale=grid,independent_scale=grid*10**18,targets=result)
if __name__=='__main__':record('audit',run(Path(sys.argv[1])))
