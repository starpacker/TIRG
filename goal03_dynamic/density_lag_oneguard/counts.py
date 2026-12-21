"""Upper bounds for absolute-path lengths in the 7,8 overlap, without touching the source fields."""
from columns import *
from fractions import Fraction as F
@cache
def cycles(rot):
    # integer projected count up to length four, momentum in [-12,12]^3
    seen=set()
    a=np.zeros((5,25,25,25),np.int64)
    a[0,12,12,12]=1
    for k in range(123):
        if k in seen:continue
        u=k;walk=[]
        while u not in seen:
            walk.append(u)
            seen.add(u)
            u=rot[u]
        assert u==k
        n=len(walk);shift=tuple(f.ix[walk].sum(axis=0))
        for j in range(n,5):
            a[j]+=np.roll(a[j-n],shift,axis=(0,1,2))
    return a
@cache
def support():
    a=cycles(tuple(range(123)))>0
    # fixed-momentum X + i may reach 13 and further reach 19
    return np.pad(a,((0,0),(8,8),(8,8),(8,8)))
@cache
def choices(p,c,n,d,e):
    x=f.ix;a=np.array(p)
    t=support()
    def take(l,v):return t[(l,*np.moveaxis(v+20,-1,0))]
    h=x[take(n-d-c,x+a)]
    k=x[take(n-e-c,x+a)]
    w=h[:,None,:]+k[None,:,:]+a
    hit=take(c-n+d+e,w)
    if d==e and (n,d)!=(7,3):hit=np.triu(hit)
    return int(hit.sum())
def lengths(i):
    g=f.stab((i,))
    a=sum(cycles(tuple(sym[j]))for j in g)
    out={}
    for n,d,e in [(7,2,2),(7,2,3),(7,3,3),(8,3,3)]:
        for c in range(n-d-e,n-max(d,e)+1):
            if d==e and c==n-d:continue
            count=Counter()
            for z in np.argwhere(a[c]):
                k=tuple(sorted(abs(z-12+np.array(i))))
                count[k]+=int(a[(c,*z)])
            total=sum(w*choices(k,c,n,d,e)for k,w in count.items())
            assert total%len(g)==0
            out[str((n,d,e,c))]=total//len(g)
    return out
def radius():
    # positive D4 bound after separating the three terms of beta
    T=Counter();modes=list(map(tuple,f.ix.tolist()))
    val={v:F(1487,500)+9*sum(x*x for x in v)for v in modes}
    for x in modes:
        for y in modes:
            t=tuple(a+b for a,b in zip(x,y))
            if t not in val:continue
            beta=F(412,1000)+F(9,100)*sum(k*k for k in x+y+t)
            T[t]+=beta*beta*val[t]/val[x]/val[y]
    return max(T.values())
def main():
    q={f.abc[i]:lengths(i)for i in (f.root[0],f.root[2])}
    q['hs']=str(radius())
    print(q)
    p=home0/'counts.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(q,g,indent=1);g.write('\n')
    if p.exists():assert json.loads(p.read_bytes())==q
if __name__=='__main__':main()
