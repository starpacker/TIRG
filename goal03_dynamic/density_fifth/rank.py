"""Fifth degree, compressed by the free-leg rate and cubic image of the surviving word."""
from pathlib import Path
import sys
from functools import lru_cache
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'cubic_control'))
import quick as qk
sys.path.insert(0,str(folder.parent/'density_four'))
import reverse4 as src
from reverse4 import s,c,F,Counter,defaultdict,rate,zero,neg,remove,splits,cache,order,total,root,end,json,install,combinations_with_replacement
from math import factorial,prod
assert __debug__ and s.here==folder.parent/'static_bridge' and tuple(order)==tuple(qk.X)

def all_targets(n):
    pairs=defaultdict(list)
    for i,j in combinations_with_replacement(range(123),2):
        pairs[qk.w[i]+qk.w[j]].append(bytes((i,j)))
    freq=Counter()
    for t in combinations_with_replacement(range(123),n-2):
        u=bytes(t)
        for p in pairs[-sum(qk.w[i] for i in t)]:
            if p[1]<=u[0]:freq[qk.canon(p+u)]+=1
    assert all(qk.orbit(k)==v and qk.mom(k)==zero for k,v in freq.items())
    return freq

@lru_cache(45000)
def routes(A,E,M,N):
    slots=M+E
    out=[]
    def follow(i,old,keep,must,dq,p):
        if i==len(slots):
            b=old+keep
            if N-3<=len(b)<=N and len(must)<=3+len(b)-N:
                out.append((qk.canon(qk.enc(b)),must,dq,p))
            return
        x=slots[i]
        shift=s.q[x] if i<len(M) else F()
        follow(i+1,old,keep+(x,),must,dq+shift,p)
        if len(must)<3:
            follow(i+1,old,keep,must+(neg(x),),dq-shift,p/s.q[x])
        if neg(x) in old:
            f=old.count(neg(x))
            follow(i+1,remove(old,(neg(x),)),keep,must,dq-shift,p*f/s.q[x])
    follow(0,A,(),(),F(),F(1))
    return tuple(out)

@cache
def suffix(B,N):
    # For each allowed total q of U count r!/mult(U) per canonical final orbit.
    r=N-len(B)
    f=defaultdict(Counter)
    for U,g in qk.replacement(-sum(qk.w[i] for i in B),r):
        f[F(qk.rate(U),500)][qk.canon(B+U)]+=g
    return dict(f)
@lru_cache(100000)
def kernel(x,C,J,r,t):
    n=len(C)+len(J)+r
    if n==0:b=s.bias
    elif n==1:b=s.lin
    elif n==2:b=(c.exactrate(C)+c.exactrate(J)+t-s.m-s.q[x])/100-s.beta/2
    else:
        assert n==3
        b=-F(1,6)
    return b*s.cov(C)*factorial(n)/factorial(r)
def sum_all(N):
    install()
    packed=Counter()
    for (E,M),states in src.inputs().items():
        for S,group in states.items():
            for x,f in Counter(S).items():
                old=remove(S,(x,))
                for (A,C0),count in Counter(splits(old,3)).items():
                    if len(A)>N+len(E)+len(M):continue
                    for B,J,dq,p in routes(A,E,M,N):
                        r=N-len(B)
                        if r+len(C0)+len(J)>3:continue
                        for t in suffix(B,N):
                            v=kernel(x,C0,J,r,t)*p*(f*count)
                            if not v:continue
                            z=c.exactrate(A)+c.exactrate(J)+t
                            for early,R,T,w in group:
                                if early is None:pay=w*v
                                elif early:pay=s.fil((z+dq,),T+(z,))*(w*v)
                                else:pay=s.fil(R+(z,),T)*(w*v)
                                packed[B,t]+=pay
        print('branch',len(E),len(M),len(packed),file=sys.stderr,flush=True)
    out=Counter()
    for (B,t),v in packed.items():
        for H,a in suffix(B,N)[t].items():out[H]+=v*a
    return out
def run(N):
    a=sum_all(N)
    counts=all_targets(N)
    assert a.keys()<=counts.keys()
    known={qk.canon(qk.enc(H)):name for H,name in s.target().items()}
    ref=json.loads((s.here/'cert.json').read_bytes())
    stats=defaultdict(Counter)
    rows=[]
    center_lo=center_hi=F()
    for H,mult in sorted(counts.items()):
        if H in a:
            z=a[H]
            l=F(z.a,c.SCALE)
            u=F(z.b,c.SCALE)
        else:l=u=F()
        assert u-l<F('1e-31')
        tag=known.get(H)
        left,right=end(l,False,31),end(u,True,31)
        stats[H.count(qk.Z)]['all']+=1
        if tag:
            low,high=map(F,ref[tag]);assert low<=u and l<=high
        else:
            st=stats[H.count(qk.Z)]
            st['remaining']+=1
            st['nonzero']+=int(l*u>0)
            st['exactzero']+=int(not l and not u)
            w=F(qk.mul(H)*500**N,mult*prod(qk.q[i] for i in H))
            x=max(abs(F(left)),abs(F(right)))*10**6
            st['rms2']+=x*x*w
            st['H2']+=x*x*w*500/qk.rate(H)
            # One OU-cancelling correction on each of the new coordinates.
            t=qk.S.final(qk.dec(H),())*500*10**6/qk.rate(H)
            center_lo+=min(F(left)*t,F(right)*t)
            center_hi+=max(F(left)*t,F(right)*t)
        rows.append([tag,H.hex(),left,right])
    total=Counter()
    for st in stats.values():total.update(st)
    def fmt(st):return {**{k:st[k] for k in ('all','remaining','nonzero','exactzero')},
        'rms':end(root(st['rms2']),True,20),'Hminus1':end(root(st['H2']),True,20)}
    if N==4:
        data=json.loads((folder.parent/'density_four'/'four.json').read_bytes())
        old={qk.enc(tuple(map(tuple,H))):(F(l),F(u)) for _,H,l,u in data['rows']}
        assert len(old)==len(rows)
        for _,hexkey,l,u in rows:
            p,q=old[bytes.fromhex(hexkey)]
            assert p<=F(u) and F(l)<=q
    return dict(raw_unit='physical',norm_unit='1e-6',targets=sum(counts.values()),by_zero={z:fmt(st) for z,st in sorted(stats.items())},
      summary=fmt(total),tagged=[x[0] for x in rows if x[0]],
      diagonal_center=[end(center_lo,False,22),end(center_hi,True,22)],rows=rows)
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 5),separators=(',',':')))
