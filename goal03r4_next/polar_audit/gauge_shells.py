"""Exact shifted-Gaussian screening of all cubic-shell four-label hidden groups.
No trajectory and no additional static random inputs.
"""
from gauge_triplets import F,product,sq,rep,zero,modes,q,dot,high,cells
from collections import Counter
from math import lcm
levels=(0,1,2,3,4,6,8,9)
def bit(s):return 1<<levels.index(s)
def sign(k):return bit(1)|bit(2) if high(k) else bit(sq(k))
def shellmask(*a):return sum(bit(i) for i in a)
def shells(m):return tuple(i for i in levels if bit(i)&m)
def char(m,k):return (m&k).bit_count()&1
T=255
V=shellmask(3,9)
A=shellmask(1,2)
B=shellmask(4,6,8)
W=shellmask(2)
def gram():
    # Each input q=9|i|^2+1.6, output unweighted. Exact common denominator.
    den=lcm(*[8+45*i for i in (*levels,5)])
    m={k:(sign(k),rep(k) if high(k) else None,den//(8+45*sq(k))) for k in modes}
    c=Counter();u=Counter()
    for a,b in product(modes,repeat=2):
        i,ai,ap=m[a];j,bj,bp=m[b]
        L=set()
        if ai:L.symmetric_difference_update({ai})
        if bj:L.symmetric_difference_update({bj})
        x,y,z=(a[k]+b[k] for k in range(3))
        g=(-x,-y,-z)
        if g in m:
            k,ck,cp=m[g]
            p=L ^ ({ck} if ck else set())
            u[bool(p),i^j^k]+=dot(a,b)**2*ap*bp
        for d in modes:
            out=(-x-d[0],-y-d[1],-z-d[2])
            if out not in m:continue
            k,ck,cp=m[d];v,le,_=m[out]
            p=L ^ ({ck} if ck else set()) ^ ({le} if le else set())
            c[bool(p),i^j^k^v]+=ap*bp*cp
    return [{key:F(x)*scale for key,x in t.items() if x} for scale,t in (
        (F(2*81*25,2500*4000*den**2),u),(F(125,6*4000*den**3),c))]
def chars(t,selector):
    return [sum(((-1)**char(m,k))*q for (g,k),q in t.items() if selector(g,k)) for m in range(256)]
def prices(tables):
    # The sign of every translation-invariant monomial kills the half-period axis.
    dead=shellmask(1,3,9)
    for table in tables:assert all(not char(dead,k) for g,k in table)
    # Quotient out the dead sign by setting shell 9 to zero.
    data=[]
    for table in tables:
        x=chars(table,lambda g,k:g)
        y=chars(table,lambda g,k:k!=0)
        ga=chars(table,lambda g,k:not g and not char(V,k))
        data.append((x,y,ga))
    def mean(val,m):
        return sum(val[l] for l in m)/len(m)
    def result(group):
        out=[]
        for x,y,ga in data:
            a=mean(x,group)
            b=y[0]-mean(y,group)
            d=x[0]
            e=ga[0]-mean(ga,group)
            out.extend((a,b,d,e))
        return tuple(out)
    def four(u,v):return result((0,u,v,u^v))
    def show(title,y):print(title,'f projected,var,Gamma-total,extra-Gamma-V field and C same',*[float(a) for a in y])
    cost,proj=cells()
    assert four(T,V)[0]==cost['G4'] and four(A,B)[0]==cost['full']
    print('Exact units E||mu||^2 h/4 for normalized Girsanov displacement')
    show('old',four(T,V));show('minimal f group',four(A,B))
    show('extra W',result((0,T,V,T^V,W,T^W,V^W,T^V^W)))
    show('all',result(range(256)))
    seen=set()
    rows=[]
    for u,v in product(range(1,128),repeat=2):
        if v<=u:continue
        tri=tuple(sorted((u,v,u^v)))
        if tri in seen:continue
        seen.add(tri)
        charges=four(*tri[:2])
        rows.append((charges[0]+charges[4],tuple(map(shells,tri)),charges))
    assert len(rows)==2667
    rows.sort()
    assert min(r[2][0] for r in rows)==cost['full']
    print('groups, f-optima',len(rows),sum(r[2][0]==cost['full'] for r in rows))
    for x,y,z in rows[:5]:show(str(y),z)
    # Diagnostic. Retain the exact two uniform-direction variances in (3), ignoring
    # the posterior supremum and cap. Used only to screen candidate groups.
    s=sum(F(992,1000)**j for j in range(16))
    def pilot(u):
        a=F('.008');b=F('.00175')
        return s*(u[0]+u[4])+(16-s+a*s/2)*(u[2]+u[6])+((16-s)*b/a+b*s/2)*(u[1]+u[5])
    current=pilot(four(T,V));new=pilot(four(A,B))
    opt=min((pilot(z),y,z) for _,y,z in rows)
    print('16-step formal proxy, old, proposed, best',float(current),float(new),float(opt[0]))
    show(str(opt[1]),opt[2])
    pairs={(A,B):'simple',tuple(sum(1<<levels.index(k) for k in j) for j in opt[1][:2]):'best'}
    for (m,n),name in pairs.items():
        print(name,'masks',m,n,'changed quartic component',float(four(m,n)[7]))
if __name__=='__main__':
    assert __debug__
    prices(gram())
