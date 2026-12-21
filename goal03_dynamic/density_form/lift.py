"""Four-node Wick diagrams for the first stationary Poisson lift h."""
from barrier import *
from itertools import combinations,permutations
from math import prod,isqrt
assert __debug__
vertices=tuple(range(4))
edges=tuple(combinations(vertices,2))
perms=[tuple(edges.index(tuple(sorted([p[i],p[j]]))) for i,j in edges) for p in permutations(vertices)]
def degrees(key):return tuple(sum(k for k,e in zip(key,edges) if i in e) for i in vertices)
def graphs():
    sets=Counter()
    for key in product(range(5),repeat=6):
        d=degrees(key)
        if min(d)<1 or max(d)>4:continue
        y=min(tuple(key[j] for j in p) for p in perms)
        sets[y]+=1
    return sets

def coord(p):
    c=(p+9)%19-9
    y=(p-c)//19
    b=(y+9)%19-9
    return ((y-b)//19,b,c)
def rep(p):
    a,b,c=sorted(map(abs,coord(p)))
    return 361*a+19*b+c

# h_1,h_2,h_4 are constant; h_3 is multiplied into the incident
# multi-edge (if any) before projection onto its sum.
@cache
def kernel3(i,j,k):
    w=(i,j,k)
    return 2*coefficient(w)/rate(w)
den=lcm(*(kernel3(*w).denominator for w in product(shell,repeat=3)))
k3={w:int(den*kernel3(*w)) for w in product(shell,repeat=3)}
def h3(i,j,k):return k3[xyz[i],xyz[j],xyz[k]]
hq={0:F(1),1:e0,2:e1/2,4:F(-1,24)}
def energy(i):return 500*xyz[i]+1487
@cache
def table(n,c):
    # c is how many endpoints of this multi-edge have total degree 3.
    assert n>1 or c==0
    t={}
    def add(p,u,v):
        a,b=t.get(p,(0,0))
        t[p]=a+u,b+v
    if n==1:
        for i,u in P.items():add(i,u,u*energy(i))
    elif n==2:
        for i,u in P.items():
            for j,v in P.items():
                p=i+j
                if c and p not in xyz:continue
                x=u*v*(h3(i,j,p)**c if c else 1)
                add(p,x,x*(energy(i)+energy(j)))
    elif n==3 and c:
        for i,u in P.items():
            for j,v in P.items():
                k=-i-j
                if k not in xyz:continue
                x=u*v*P[k]*h3(i,j,k)**c
                add(0,x,x*(energy(i)+energy(j)+energy(k)))
    elif n==3:
        for p,(u,v) in table(2,0).items():
            for j,y in P.items():add(p+j,u*y,(v+u*energy(j))*y)
    else:
        assert n==4 and c==0
        for p,(x,y) in table(2,0).items():add(0,x*x,2*x*y)
    assert all(t[-p]==t[p]==t[rep(p)] for p in t)
    return t

def diagram(key):
    ds=degrees(key)
    implicit=set()
    tab={}
    for edge,n in zip(edges,key):
        if not n:continue
        cub={i for i in edge if ds[i]==3} if n>=2 else set()
        assert not cub&implicit
        implicit.update(cub)
        tab[edge]=table(n,len(cub))
    explicit={i for i in vertices if ds[i]==3 and i not in implicit}
    # Tree edges are solved from momentum conservation. Keep large
    # multi-edge domains on the tree wherever possible.
    tree=[];free=[]
    colors=list(vertices)
    for i,j in sorted(tab,key=lambda e:-len(tab[e])):
        if colors[i]!=colors[j]:
            tree.append((i,j))
            colors=[colors[i] if x==colors[j] else x for x in colors]
        else:free.append((i,j))
    order=[]
    while tree:
        a=Counter(i for e in tree for i in e)
        i=next(i for i in a if a[i]==1)
        e=next(e for e in tree if i in e)
        j=sum(e)-i
        tree.remove(e);order.append((i,j,e))
    free.sort(key=lambda e:-len(tab[e]))
    choices=[list(tab[e]) for e in free]
    if choices:
        mult=Counter(rep(i) for i in choices[0])
        choices[0]=list(mult)
    raw=mark=flows=0
    for values in product(*choices):
        weight=mult[values[0]] if values else 1
        s=[0]*4
        vals={}
        for e,p in zip(free,values):
            i,j=e
            s[i]+=p;s[j]-=p
            vals[e]=p
        for i,j,e in order:
            p=s[i]
            if p not in tab[e]:break
            vals[e]=p
            s[j]+=p;s[i]=0
        else:
            assert not any(s)
            for i in explicit:
                weight*=h3(*(v for e,v in vals.items() if i in e))
            x,y=weight,0
            for e,p in vals.items():
                u,v=tab[e][p]
                x,y=x*u,y*u+x*v
            raw+=x;mark+=y
            flows+=1
    assert flows>0
    pref=F(prod(fac(k) for k in ds),prod(fac(n) for n in key)*D**sum(key)*den**ds.count(3))
    pref*=prod(hq[i] for i in ds if i!=3)
    return pref*raw,pref*mark/500

def all_terms():
    m4=energy4=F()
    split=Counter()
    ngraphs=graphs()
    for key,cnt in ngraphs.items():
        raw,mark=diagram(key)
        m4+=cnt*raw
        energy4+=cnt*mark/6
        split[tuple(sorted(degrees(key)))]+=cnt*mark/6
    s3=cross=check3=F()
    for i,j,k in product(range(5),repeat=3):
        key=(i,j,0,k,0,0)
        ds=degrees(key)[:3]
        if min(ds)<1 or max(ds)>4:continue
        raw,mark=diagram(key)
        s3+=raw;cross+=mark/3
        if min(ds)>=3:check3+=mark/3
    w=weighted()
    assert check3==4*(w['p3']+w['p4'])
    assert split[1,1,1,1]==e0**4/m
    assert split[2,2,2,2]>0
    return dict(raw4=m4,raw3=s3,energy=energy4,cross=cross,groups=len(ngraphs),ordered=sum(ngraphs.values()),
                by_degree={''.join(map(str,k)):v for k,v in sorted(split.items())})
if __name__=='__main__':
    out=all_terms()
    print(float(out['raw4']),float(out['energy']),out['groups'],out['ordered'])
    for k,v in out['by_degree'].items():print(k,float(v))
