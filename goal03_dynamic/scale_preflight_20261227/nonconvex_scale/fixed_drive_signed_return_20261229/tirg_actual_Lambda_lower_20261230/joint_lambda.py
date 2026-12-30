"""Direct Lambda actual full stationary score/mean/radial joint exact certificate.
No physical integration. Adapted from a27605f signed.py geometry, original 2D z,m interval."""
from signed import *
from functools import lru_cache
def cert(t,D,R=None,max_nodes=40000):
    n,make_grid=(N,grid) if R is None else lattice(R)
    gu=(n+t*t/(4*(F(1,18)-TA/16)))/8
    # 018c2e0 actual improved G bound is eventual for R→∞, not an explicit finite R threshold.
    if R is None and t<=Q('.234'):gu=min(gu,Q('.526'))
    if R is None and t<=Q('.30'):gu=min(gu,Q('.553'))
    data=make_grid(gu);Z=6*(D+t)
    @lru_cache(maxsize=None)
    def pair(roundedY):return floor_pair(data,D,roundedY)
    def check(zlo,zhi,lo,hi,sign):
        xd=zhi-lo*lo
        if xd<=0:return F(100)
        w=AHI*hi if sign==1 else -ALO*lo
        if 162-w<=0:raise AssertionError
        j=g=F(0)
        for _ in range(7):
            if j>xd:return F(100)
            u=min(max(9*t,j+lo*lo,zlo),zhi)
            Y=(18*n+18*t*u-u*u-(162-w)*g)/EPS
            if Y<0 or Y-4*lo*lo*j<0:return F(100)
            j1,g1=pair(F(ceil(8*Y),8))
            j,g=max(j1,j),max(g1,g)
        if j>xd:return F(100)
        u=min(max(9*t,j+lo*lo,zlo),zhi)
        Y=(18*n+18*t*u-u*u-(162-w)*g)/EPS
        d=xd-j;b=Y-4*lo*lo*j
        if d<0 or b<0:return F(100)
        if sign==1:
            val=hi*max(0,18*D-2*lo*lo)
            k=2*lo
        else:
            val=hi*max(0,18*t-lo*lo-3*j)
            k=lo
        x=min(d,b/(4*k*k)) if k else d
        rhs=val+root(x*b)-k*x
        g0=max(g,Q('.353')) if R is None and t<=Q('.234') else (max(g,Q('.3429')) if R is None and t<=Q('.30') else g)
        return ALO*g0-rhs
    best=F(100);total=0;pos=neg=0
    stack=[(F(0),Z,F(0),root(Z),s,0) for s in [-1,1]]
    while stack:
        zl,zh,lo,hi,s,dep=stack.pop()
        total+=1
        if total>max_nodes:return None,total,best,'nodecap'
        if lo*lo>zh:continue
        hi=min(hi,root(zh))
        gap=check(zl,zh,lo,hi,s)
        if gap>0:
            best=min(best,gap);continue
        if dep>=24:return False,total,gap,(zl,zh,lo,hi,s)
        if zh-zl>2*(hi-lo):
            mid=(zl+zh)/2;stack.extend([(zl,mid,lo,hi,s,dep+1),(mid,zh,lo,hi,s,dep+1)])
        else:
            mid=(lo+hi)/2;stack.extend([(zl,zh,lo,mid,s,dep+1),(zl,zh,mid,hi,s,dep+1)])
    return True,total,best,''
if __name__=='__main__':
    rows=[('.234','.093',None),('.20','.12',None),('.175','.14',None),('.15625','.157',None),('.30','.020',None),
          ('.234','.08',4),('.20','.11',4),('.175','.13',4),('.15625','.145',4),
          ('.234','.09',5),('.15625','.145',5),('.234','.09',6),('.15625','.155',6)]
    import json
    out=[]
    for t,D,R in rows:
        ok,n,gap,which=cert(Q(t),Q(D),R=R)
        assert ok and gap>0
        out.append(dict(R=R if R else "sufficiently large",tau_min=-float(Q(t)),Lambda_lower=float(Q(D)),nodes=n,gap_floor_1e6=int(gap*10**6//1),gap_exact=str(gap)))
    print(json.dumps(out,indent=2))
