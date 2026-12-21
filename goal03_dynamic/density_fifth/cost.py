"""Exact second-overlap diagnostic. Only degrees <=4 contribute to gamma B^2."""
from rank import *
from collections import Counter
from itertools import combinations
from math import ceil
scale=10**28
def source():
    table=json.loads((folder/'five.json').read_bytes())
    z={bytes.fromhex(h):(F(l)*10**6,F(r)*10**6) for tag,h,l,r in table['rows'] if not tag and (F(l) or F(r))}
    assert len(z)==4714
    assert all(H==qk.canon(H) and len(H)==5 and qk.mom(H)==zero for H in z)
    return z
def prior():
    trial=json.loads((folder.parent/'density_four'/'trial.json').read_bytes())
    return {bytes.fromhex(h):F(int(x),10**25) for h,x in trial}
def low(H):
    # Four old survivors before contractions; keeping at most four slots
    # requires no more new legs than old contractions.
    D=Counter()
    for a,an in Counter(H).items():
        R=H.replace(bytes([a]),b'',1)
        for b in range(4):
            for C,mm in Counter(bytes(R[i] for i in pos) for pos in combinations(range(4),b)).items():
                U=R
                for v in C:U=U.replace(bytes([v]),b'',1)
                for k in range(1+min(3-b,b)):
                    for s,y in qk.vertex(a,C,k):
                        if y:D[qk.canon(U+s)]+=an*mm*y
    return D
def run():
    z=source()
    frozen=prior()
    original=sum(qk.S.final(qk.dec(h),())*x for h,x in frozen.items() if len(h)<=4)
    Lo,Hi=Counter(),Counter()
    n=0
    for H,(a,b) in z.items():
        A=a*500*scale//qk.rate(H)
        B=ceil(b*500*scale/qk.rate(H))
        assert qk.S.final(qk.dec(H),())==0
        for h,v in low(H).items():
            assert 1<=len(h)<=4
            Lo[h]+=min(v*A,v*B)
            Hi[h]+=max(v*A,v*B)
            n+=1
    assert Lo.keys()==Hi.keys()
    rows={}
    totals=F(),F()
    charged=F()
    for i in range(1,5):
        a,b,h2,other,l=F(),F(),F(),F(),0
        for H,v in Lo.items():
            if len(H)!=i:continue
            l+=1
            lowx=F(v,scale*qk.B)
            highx=F(Hi[H],scale*qk.B)
            u=qk.S.final(qk.dec(H),())*500/qk.rate(H)
            a+=min(u*lowx,u*highx)
            b+=max(u*lowx,u*highx)
            w=F(qk.mul(H)*500**(i+1),qk.orbit(H)*prod(qk.q[k] for k in H)*qk.rate(H))
            h2+=max(lowx**2,highx**2)*w
            if H not in frozen:other+=max(lowx**2,highx**2)*w
        totals=(totals[0]+a,totals[1]+b)
        charged+=h2
        rows[i]=dict(count=l,second_center=[end(a,False,24),end(b,True,24)],
                     Hminus1=end(root(h2),True,22),outside_prior=end(root(other),True,22))
    return dict(unit='1e-6',source=len(z),already_directions=len(z.keys()&frozen.keys()),
            enlarged=len(z.keys()|frozen.keys()),visits=n,low=rows,
            old_center=[end(original,False,24),end(original,True,24)],first_center_exact='0',
            second_center=[end(totals[0],False,24),end(totals[1],True,24)],
            first_Hminus1_degrees_1_to_4=end(root(charged),True,22),high_omitted=True)
if __name__=='__main__':print(json.dumps(run(),indent=1))
