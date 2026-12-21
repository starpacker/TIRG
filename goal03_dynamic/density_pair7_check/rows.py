"""Targeted reverse extraction of directed source words, without the five-leg bin factorization."""
from pathlib import Path
import sys,json,gzip,hashlib,struct
from fractions import Fraction as F
from collections import Counter
from functools import cache
from itertools import combinations
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_middle_check'))
from independent import modes,num,swap,plus,Q,zero,opp,action,lin,up
def compare(data,name):
    path=here/name
    if '--store'in sys.argv:
        with path.open('x',encoding='utf8')as f:json.dump(data,f,indent=1);f.write('\n')
    else:assert json.loads(path.read_bytes())==data
    print(json.dumps(data,indent=1))
out7=struct.Struct('<7sx16sQQ')
solver=struct.Struct('<16s16sQ')
def dec(k):return int.from_bytes(k,'little',signed=True)
def enc(k):return k.to_bytes(16,'little',signed=True)
@cache
def rep(H):
    v=action(H)
    return min(v),len(v)
@cache
def rate(H):return sum(Q[modes[k]]for k in H)
@cache
def complete(p):return tuple((a,num[plus(p,opp(i))])for a,i in enumerate(modes)if plus(p,opp(i))in num)
def select():
    A=(3,0,0);B=(2,2,1);C=(-2,-2,0);D=(0,0,-1);E=(1,-2,2)
    tags=[]
    def take(*w):
        assert len(w)<=7 and plus(*w)==zero
        H=bytes(num[t]for t in w)+bytes([61])*(7-len(w))
        tags.append(rep(H)[0])
    take()
    for p in (A,B,(1,0,0),(1,1,0),(1,-1,2)):take(p,opp(p))
    take(B,C,D)
    take(B,opp(B),A,opp(A))
    take(B,opp(B),B,opp(B))
    take(B,C,D,E,opp(E))
    take(B,C,D,B,C,D)
    take(A,opp(A),A,opp(A),A,opp(A))
    take(B,C,D,E,opp(E),A,opp(A))
    take(B,C,D,(1,0,0),(1,0,0),(-2,1,0),(0,-1,0))
    assert len(tags)==len(set(tags))
    return tags
def weights(H):
    # First find the set of ordered-coordinate input multisets that can reach
    # this single directed target. An input may arise from several target pairs.
    assert H==rep(H)[0]
    pre=set()
    for x,y in combinations(range(7),2):
        U=bytes(h for j,h in enumerate(H) if j not in (x,y))
        for i,j in complete(plus(modes[H[x]],modes[H[y]])):
            pre.add(bytes(sorted((*U,i,j))))
    # Then enumerate the two ordered old positions. A contracted old slot j
    # contributes 1/q_j, times -1/2 and ordered outputs. No use of stabs(V5).
    A=Counter()
    for V in pre:
        k,O=rep(V)
        coef=F()
        for i,a in enumerate(V):
            for j,b in enumerate(V):
                if j==i:continue
                rest=bytes(x for t,x in enumerate(V)if t!=i and t!=j)
                rem=list(H)
                for u in rest:
                    if u not in rem:break
                    rem.remove(u)
                else:
                    assert len(rem)==2 and plus(*(modes[x]for x in rem))==plus(modes[a],modes[b])
                    coef-=F(1+int(rem[0]!=rem[1]),2)/Q[modes[b]]
        assert coef<0
        A[k]+=coef*rep(H)[1]/(O*rate(V))
    A[H]+=7*lin/rate(H)
    return A,len(pre)
def formula(tags):
    return {t:weights(t)for t in tags}
def check(tags,data):
    out=[]
    for H,(A,n)in tags.items():
        g,b,x,r,e=data[H]
        exact=g-x+sum(c*data[k][2]for k,c in A.items())
        delta=abs(exact-r)
        assert delta+b<=e,(H,e,b,float(delta))
        out.append(dict(key=H.hex(),zeros=H.count(61),orbit=rep(H)[1],predecessors=n,
                    predecessor_orbits=len(A),g=g,b=b,x=x,r=r,e=e,
                    difference_upper=up(delta),used=up((delta+b)/e)))
    return out
def read(work,tags):
    keys=set().union(*(set(A)for A,n in tags.values()))
    found={}
    dg=hashlib.sha256()
    da=hashlib.sha256()
    n=0
    with (work/'out7').open('rb') as f,(work/'ans7_7').open('rb') as a:
        while q:=f.read(40*8192):
            w=a.read(len(q))
            assert len(w)==len(q)
            dg.update(q);da.update(w)
            for j in range(0,len(q),40):
                k=q[j:j+7]
                if k in keys:
                    H,g,b,h=out7.unpack_from(q,j)
                    x,r,e=solver.unpack_from(w,j)
                    assert H not in found
                    found[H]=dec(g),b,dec(x),dec(r),e
            n+=len(q)//40
        assert not a.read(1)
    assert found.keys()==keys and n==2361188
    assert dg.hexdigest()==json.loads((here.parent/'density_seven'/'checked.json').read_bytes())['sha256']
    raw=b''.join(out7.pack(k,enc(g),b,0)+solver.pack(enc(x),enc(r),e)for k,(g,b,x,r,e)in sorted(found.items()))
    if '--store'in sys.argv:
        with (here/'selected.gz').open('xb')as u:u.write(gzip.compress(raw,mtime=0))
    else:assert gzip.decompress((here/'selected.gz').read_bytes())==raw
    return dict(rows=n,selected=len(found),out7=dg.hexdigest(),ans7=da.hexdigest(),tests=check(tags,found))
def stored(tags):
    data=gzip.decompress((here/'selected.gz').read_bytes())
    found={}
    for j in range(0,len(data),80):
        k,g,b,h=out7.unpack_from(data,j)
        x,r,e=solver.unpack_from(data,j+40)
        found[k]=dec(g),b,dec(x),dec(r),e
    old=json.loads((here/'rows.json').read_bytes())
    assert len(found)==old['selected']
    assert old['tests']==check(tags,found)
    print('directed checks passed',len(tags),len(found))
if __name__=='__main__':
    tags=formula(select())
    if len(sys.argv)>1:compare(read(Path(sys.argv[1]),tags),'rows.json')
    else:stored(tags)
