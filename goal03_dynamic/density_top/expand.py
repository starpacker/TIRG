"""Expand exact orbit representatives of the highest two layers in bounded RAM."""
from roots import *
from contextlib import ExitStack
import tempfile,zlib,struct
from math import isqrt
row=struct.Struct('=8s16sQ')
P=10**36
B=10**44
A=c.SCALE//P
assert A*P==c.SCALE
def stream(N):
    # Returns (H, lower * P, upper * P) after merging all repeated images.
    with ExitStack() as ctx:
        files=[ctx.enter_context(tempfile.TemporaryFile(buffering=65536)) for _ in range(160)]
        for B0,t,l,u in load_terms(N):
            assert B0==qk.canon(B0) and l<=u
            k=-sum(qk.w[i] for i in B0)
            for U,m in suffix(k,N-len(B0))[t]:
                H=qk.canon(B0+U)
                x=l*m//A
                w=-((-u*m)//A)-x
                files[zlib.crc32(H)%len(files)].write(row.pack(H.ljust(8,b'\xff'),x.to_bytes(16,'little',signed=True),w))
        for f in files:
            f.seek(0)
            d={}
            for h,x,w in row.iter_unpack(f.read()):
                a,b=d.get(h,(0,0))
                d[h]=a+int.from_bytes(x,'little',signed=True),b+w
            for h,(a,w) in d.items():
                yield h[:N],a,a+w
            del d
def upper_sq(q):
    # ceil(sqrt(q / 1e44) * 1e22).
    return s.end(F(1+isqrt(q-1),10**22),True,22) if q>0 else '0'
def price(N,old):
    need={H for H in old if len(H)==N}
    stats=defaultdict(Counter)
    merged=hits=0
    maxwidth=0
    for H,a,b in stream(N):
        merged+=1
        assert a<=b
        maxwidth=max(maxwidth,b-a)
        if H in need:
            l,r=old[H]
            assert l*P<=b and a<=r*P
            need.remove(H)
            continue
        z=H.count(qk.Z)
        totals=stats[z]
        if a*b<=0:
            totals['uncertain']+=1
        else:totals['nonzero']+=1
        num=max(abs(a),abs(b))**2*10**12*qk.mul(H)*500**N*B
        den=P*P*qk.orbit(H)*prod(qk.q[i] for i in H)
        totals['rms2']+=-((-num)//den)
        totals['h2']+=-((-500*num)//(den*qk.rate(H)))
        hits+=1
    assert not need
    allrows=Counter()
    for d in stats.values():allrows.update(d)
    def fmt(d):
        return dict(nonzero=d['nonzero'],uncertain=d['uncertain'],
            rms=upper_sq(d['rms2']),Hminus1=upper_sq(d['h2']))
    return dict(degree=N,unit='1e-6',max_width_units=maxwidth,scale=P,
        merged=merged,previous=merged-hits,by_zero={i:fmt(v) for i,v in sorted(stats.items())},
        remaining=fmt(allrows))
if __name__=='__main__':
    old=qk.assemble_input()[1]
    ns=[int(x) for x in sys.argv[1:]] or [7,8]
    print(json.dumps([price(N,old) for N in ns],indent=1))
