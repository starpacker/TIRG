"""Direct rational multiplication on single marker words, not using the Schur grouping."""
from charge import *
from collections import defaultdict
from itertools import combinations_with_replacement
from math import prod
@cache
def drift(i):
    out=[]
    if i==(0,0,0):out.append(((),constant))
    out.append(((i,),lin))
    for a in ball:
        b=add(i,neg(a))
        if b in Q and a<=b:
            term=-F('.412')-F('.18')*sum(r*t for r,t in zip(a,b))
            out.append(((a,b),term*(1 if a==b else 2)))
    for a,b in combinations_with_replacement(ball,2):
        c=add(i,neg(add(a,b)))
        if c in Q and b<=c:
            out.append(((a,b,c),-F(1,prod(fac(v)for v in Counter([a,b,c]).values()))))
    return out
@cache
def wick(H):return prod(fac(k)for k in Counter(H).values())/prod(Q[i] for i in H)
def one(i,H,quick=False,fullcheck=False):
    m=len(H)
    full=tuple(sorted(H+(i,)))
    assert not sq(tuple(map(sum,zip(*full))))
    j=sum(bool(sq(h))for h in full)
    K=sum(sq(h)for h in full)
    q=rate(m+1,K)
    T=Counter({i:F(-1)})
    for b in full:T[b]+=2*Q[i]/q
    ns=wick(H)
    assert sum(v*v*wick(full[:full.index(b)]+full[full.index(b)+1:])for b,v in T.items())==ns
    assert sum(Q[b]*v for b,v in T.items())==Q[i]
    dst=Counter()
    for b,v in T.items():
        rem=list(full);rem.remove(b)
        def mult(R,J,val,Y):
            if len(R)+len(J)+len(Y)<(1 if fullcheck else 6):return
            if not J:
                dst[tuple(sorted(R+Y))]+=val;return
            u=J[0];p=neg(u)
            mult(R,J[1:],val,Y+[u])
            if p in R:
                R0=list(R);R0.remove(p)
                mult(R0,J[1:],val*R.count(p)/Q[u],Y)
        for A,a in drift(b):
            mult(rem,A,v*a,[])
    G=Counter()
    for A,y in dst.items():
        if y:G[len(A)]+=y*y*wick(A)/sum(Q[l]for l in A)
    vals={}
    for n in range(m-3 if fullcheck else 6,m+4):
        x=G[n]/ns
        if quick:
            src=json.loads((here/('audit_full.json' if fullcheck else 'audit.json')).read_bytes())[str(m)]['rows'][str(n)]
            assert ceil6(root(x))==src[0]
            continue
        ans=apply(m,n,{(j,K):F(1)})
        assert 0<=x<=ans
        vals[n]=[ceil6(root(x)),ceil6(root(ans))]
    return dict(i=i,H=H,K=K,j=j,rows=vals)
def run(quick=False,fullcheck=False):
    a=(1,0,0);c=(1,2,0);d=(-1,-1,0);t=(1,-1,1);z=(0,0,0)
    if fullcheck:
        return {len(h):one(i,tuple(sorted(h)),quick,True)for i,h in [
            (a,(neg(a),c,neg(c),t,neg(t))),
            (d,(a,c,d,z,z,z)),(c,(neg(c),a,neg(a),z,z,z,z)),
            (d,(a,c,d,t,neg(t),t,neg(t),z)),
            (d,(neg(d),a,neg(a),a,neg(a),t,neg(t),c,neg(c)))]}
    return {len(h):one(i,tuple(sorted(h)),quick)for i,h in [
        (a,(c,d,d)),(d,(a,c,d,z)),(a,(neg(a),c,neg(c),t,neg(t))),
        (d,(a,c,d,z,z,z)),(c,(neg(c),a,neg(a),z,z,z,z))]}
if __name__=='__main__':
    fullcheck='--full'in sys.argv
    path=here/('audit_full.json' if fullcheck else 'audit.json')
    tab=run('--quick'in sys.argv,fullcheck)
    for i,v in tab.items():print(i,v['rows'],flush=True)
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(tab,f,indent=1);f.write('\n')
    elif '--quick'not in sys.argv:assert json.loads(json.dumps(tab))==json.loads(path.read_bytes())
