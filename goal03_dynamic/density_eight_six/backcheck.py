"""Inverse labelled contractions for selected ranks four through six."""
from transfer import q,here,Path,json,sys,struct,hashlib,gzip,middle,record
from math import prod,comb
from itertools import combinations_with_replacement
from collections import Counter
from functools import cache
low=here.parent/'density_eight_low'
def table(folder,name):
    buf=gzip.decompress((folder/name).read_bytes())
    cfg=json.loads((folder/'checked.json').read_bytes())
    assert hashlib.sha256(buf).hexdigest()==cfg['sha256']
    assert cfg['source']['sha256']==json.loads((here.parent/'density_oct/action3.json').read_bytes())['sha256']
    return buf
def choose():
    best={}
    def emit(H,l,h):
        n=len(H)
        a=max(l*l,h*h)*q.mul(H)
        b=q.orbit(H)*q.rate(H)*prod(q.q[i]for i in H)
        if n not in best or best[n][0]*b<a*best[n][1]:best[n]=(a,b,H)
        if H==bytes([61])*n:best[-n]=(a,b,H)
    for k,l,h in json.loads(table(low,'returned.json.gz')):
        emit(bytes.fromhex(k),l,h)
    for H,X,e,c in middle.fmt.iter_unpack(table(here,'rows.gz')):
        z=int.from_bytes(X,'little',signed=True)
        emit(H,z-e,z+e)
    assert set(best)=={-6,-5,-4,4,5,6}
    rows={v[2]for v in best.values()}
    values={}
    for k,l,h in json.loads(table(low,'returned.json.gz')):
        H=bytes.fromhex(k)
        if H in rows:values[H]=(l*10**18,h*10**18)
    for H,X,e,c in middle.fmt.iter_unpack(table(here,'rows.gz')):
        if H in rows:
            z=int.from_bytes(X,'little',signed=True)
            values[H]=((z-e)*10**28,(z+e)*10**28)
    return values
@cache
def closed(n):
    words=[]
    for t in combinations_with_replacement(range(123),n-1):
        a=q.ix.get(-sum(q.w[j]for j in t),-1)
        if a>=t[-1]:words.append(bytes(t+(a,)))
    assert len(words)=={2:62,3:1178,4:25491}[n]
    return words
def inverse(J):
    acc=Counter()
    def add(W,A,t):
        H=W+A
        k=int(t>=0)
        n=prod(comb(H.count(i),a)for i,a in Counter(A).items())
        value=0
        for j,d in enumerate(A):
            raw=q.vertex(d,tuple(A[:j]+A[j+1:]),k)
            assert len(raw)==1 and raw[0][0]==(bytes([t])if k else b'')
            value+=raw[0][1]
        acc[q.canon(H)]+=n*value
    for A in closed(8-len(J)):add(J,A,-1)
    if len(J)==6:
        for t in set(J):
            W=J.replace(bytes([t]),b'',1)
            for A,_ in q.replacement(q.w[t],3):add(W,A,t)
    q.vertex.cache_clear()
    return acc
def run(w):
    out=choose()
    inv={J:inverse(J)for J in out}
    need={H for weights in inv.values()for H in weights}
    source={}
    sha=hashlib.sha256()
    with (w/'candidate8_3').open('rb')as f:
        while buf:=f.read(24*125000):
            sha.update(buf)
            for H,v in struct.iter_unpack('<8s16s',buf):
                if H in need:
                    assert H not in source
                    source[H]=int.from_bytes(v,'little',signed=True)
    assert source.keys()==need and sha.hexdigest()==json.loads((here.parent/'density_oct/action3.json').read_bytes())['sha256']
    result={}
    for J,A in inv.items():
        l=r=0
        m=q.orbit(J)*500*10**28
        for H,c in A.items():
            n=c*m*source[H]
            d=q.B*q.rate(H)*q.orbit(H)
            l+=n//d;r+=-((-n)//d)
        a,b=out[J]
        assert a<=l<=r<=b,(J.hex(),a,b,l,r)
        result[J.hex()]=dict(sources=len(A),native=[a,b],direct=[l,r])
    return dict(scale=10**46,unique_sources=len(need),selected=result)
if __name__=='__main__':record('backcheck',run(Path(sys.argv[1])))
