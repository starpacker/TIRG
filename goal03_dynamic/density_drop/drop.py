"""All one-Poisson transfers of the not-yet-counted sixth through eighth static layers to ranks <=5."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_common'))
from centers import src,q,F,json,prod,cache,gzip,Q,W,L,D,S,lcm,stats,Counter,defaultdict
from math import comb,ceil,isqrt
from functools import lru_cache
from itertools import combinations
assert __debug__ and src.here==base.parent/'density_top'
unit=10**55
Z=lcm(25000,q.S.lin.denominator,q.S.bias.denominator)
den=L**4*Z*unit
def coeff(a,k):
    if (a,k)==(1,0):z=Z*q.S.bias
    elif (a,k)==(2,0):z=Z*q.S.lin
    elif (a,k) in ((3,0),(2,1)):z=Z//25000
    elif (a,k) in ((4,0),(3,1)):z=-Z
    else:raise ValueError((a,k))
    assert z==int(z)
    return int(z)*L**(4-a)
@cache
def masks(n,i):
    return [(u,tuple(x for x in range(n)if x not in u)) for u in combinations(range(n),i)]
def add(acc,H,x,y,b):
    if not b:return
    if b<0:x,y=y,x
    row=acc.get(H)
    if row is None:acc[H]=[x*b,y*b]
    else:
        row[0]+=x*b
        row[1]+=y*b
def fixed(a,b,s):
    # Floor / ceiling of both endpoints with the same positive denominator s.
    return a//s,-((-b)//s)
def collapse(tot,H,x,y):
    """Direct old subword choice, for the sixth order and the old subtractions."""
    n=len(H)
    for a in range(n-5,5):
        free=(a<=3 and n-a<5)
        scale0=coeff(a,0)
        scale1=coeff(a,1) if free else None
        for u,v in masks(n,a):
            slots=[H[i]for i in u]
            p=sum(W[i]for i in slots)
            if p and (not free or p not in q.ix):continue
            rem=bytes(H[i]for i in v)
            l=sum(Q[i]for i in slots)
            g=prod(D[i]for i in slots)
            if not p:
                val=l if a!=3 else l*(l-22087)-2*sum(S[i]for i in slots)
                add(tot,rem,x,y,scale0*val*g)
            if free:
                j=q.ix[p]
                val=l if a==3 else l*(l+Q[j]-22087)-2*sum(S[i]for i in slots)
                add(tot,bytes(sorted(rem+bytes((j,)))),x,y,scale1*val*g)
def subtracted(tot,old,n):
    for H,(a,b) in old.items():
        if len(H)==n:
            s=q.rate(H)
            lo,hi=fixed(-b*unit*10**6,-a*unit*10**6,s)
            collapse(tot,H,lo,hi)

def six_rows(tot,old):
    with gzip.open(base.parent/'density_six'/'words6.json.gz','rt',encoding='ascii') as fp:
        rows=json.load(fp)
    for prev,h,a,b in rows:
        H=bytes.fromhex(h)
        assert prev==(H in old)
        if prev:continue
        assert len(a.split('.')[1])==len(b.split('.')[1])==31
        x,y=fixed(int(a.replace('.',''))*10**30,int(b.replace('.',''))*10**30,q.rate(H))
        collapse(tot,H,x,y)

@lru_cache(maxsize=256)
def moves(P,r,v,k,j):
    # v of the r suffix legs contract in the replacement. Remain grouped by
    # total frequency. k = 1 leaves a single new leg indexed by p.
    if not k:choices=(0,)
    elif not v:choices=(j,) if j in q.ix else ()
    elif r==v:choices=(j+P,) if j+P in q.ix else ()
    else:choices=W
    out=[]
    for p in choices:
        h=p-j
        if v==0 and h or v==1 and h not in q.ix:continue
        if r==v and h!=P:continue
        if r-v==1 and P-h not in q.ix:continue
        if v==3:assert h==P
        tail=bytes((q.ix[p],)) if k else b''
        ref=stats(h,v)
        if not ref:continue
        for rem,m in q.replacement(P-h,r-v):
            y=tail+rem
            t=q.rate(rem)
            for u,(s,g)in ref.items():
                out.append((y,t+u,u,m*s,m*g))
    return out

def high_rows(tot,n):
    grouped=defaultdict(dict)
    for B,t,l,h in src.load_terms(n):
        assert t not in grouped[B]
        grouped[B][t]=fixed(l*10**6,h*10**6,q.rate(B)+t)
    visits=Counter()
    for B,source in grouped.items():
        r=n-len(B)
        P=-sum(W[i]for i in B)
        for a in range(n-5,5):
            for k in range(1+min(4-a,5+a-n)):
                cost=coeff(a,k)
                cubic=(a,k)==(3,0)
                for v in range(min(a,r)+1):
                    w=cost*comb(r,v)
                    for I,J in masks(len(B),a-v):
                        C=tuple(B[i]for i in I)
                        m=moves(P,r,v,k,sum(W[i]for i in C))
                        if not m:continue
                        visits[str((a,k))]+=len(m)
                        remain=bytes(B[i]for i in J)
                        g=w*prod(D[i]for i in C)
                        j=sum(Q[i]for i in C)
                        z=2*sum(S[i]for i in C)
                        for rem,t,u,cov,s2 in m:
                            x,y=source[t]
                            l=j+u
                            coeff0=(l*(l-22087)-z)*cov-2*s2 if cubic else l*cov
                            add(tot,bytes(sorted(remain+rem)),x,y,coeff0*g)
    assert visits==q.read('density_common/support')[str(n)]['return_cost']['by_suffix']
    moves.cache_clear()
    return visits

@cache
def old_table():return q.assemble_input()[1]

def no_source(n,H):
    # All remaining source words in these ranks have at most two zero legs.
    # Only the seventh-to-fifth action has one newly emitted leg.
    return n in (7,8) and H.count(q.Z)>2+int(n==7 and len(H)==5)

def rows(n):
    old=old_table()
    tmp={}
    if n==6:
        counts=None
        six_rows(tmp,old)
    else:
        counts=high_rows(tmp,n)
        subtracted(tmp,old,n)
    print('raw',n,len(tmp),file=sys.stderr,flush=True)
    merged={}
    for H,(x,y) in tmp.items():add(merged,q.canon(H),x,y,1)
    for H,(a,b) in tuple(merged.items()):
        if no_source(n,H):
            assert a<=0<=b
            del merged[H]
    assert all(a*b>0 for a,b in merged.values())
    return merged,counts
def collapse_all():
    for n in (6,7,8):
        layer,visits=rows(n)
        for H,(x,y)in layer.items():
            assert 1<=len(H)<=5 and x<=y and H==q.canon(H) and q.mom(H)==q.zero
        print('merged',n,len(layer),file=sys.stderr,flush=True)
        yield str(n),layer,visits

def outrows(data):
    def endpoint(x,up):
        return src.s.end(F(x,den*10**6),up,40)
    return [[H.hex(),endpoint(x,False),endpoint(y,True)] for H,(x,y) in
         sorted(data.items(),key=lambda item:(len(item[0]),item[0]))if x or y]
def path(n):
    return base/('rows.json.gz'if n=='all'else 'from'+n+'.json.gz')
def read_rows(n):
    with gzip.open(path(n),'rt',encoding='ascii')as fp:return json.load(fp)
def merged_rows():
    total={}
    for n in ('6','7','8'):
        for h,x,y in read_rows(n):
            assert len(x.split('.')[1])==len(y.split('.')[1])==40
            add(total,bytes.fromhex(h),int(x.replace('.','')),int(y.replace('.','')),1)
    assert all(x*y>0 for x,y in total.values())
    return [[H.hex(),src.s.end(F(x,10**40),False,40),src.s.end(F(y,10**40),True,40)]
            for H,(x,y)in sorted(total.items(),key=lambda item:(len(item[0]),item[0]))]
def table_rows():
    for n,data,cnt in collapse_all():yield n,outrows(data),cnt
    yield 'all',merged_rows(),None
def run(write=False):
    for n,j,cnt in table_rows():
        if write and not path(n).exists():
            with path(n).open('xb') as stream:
                with gzip.GzipFile(filename='',mode='wb',fileobj=stream,mtime=0) as fp:
                    fp.write(json.dumps(j,separators=(',',':')).encode('ascii'))
        assert j==read_rows(n)
        print(json.dumps(dict(input=n,output_rows=len(j),visits=cnt)),file=sys.stderr,flush=True)
if __name__=='__main__':run('--write'in sys.argv)
