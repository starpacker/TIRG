"""Integrate x and all later events at once in the first reverse-endpoint coefficient."""
from modes4 import *
from math import lcm,ceil,isqrt
grid=10**44
ord0=88
assert 729*F(6**(ord0+1),fac(ord0+1))<F(1,grid)
@cache
def simplex_fixed(rates):
    # Laplace transform of a Dirichlet(1,...,1) vector on a unit ordered simplex.
    n=len(rates)
    z=[1]+[0]*ord0
    for i in range(n):
        x=-sum(rates[i:])
        assert abs(x)<=6*D
        for l in range(1,ord0+1):z[l]+=x*z[l-1]
    a=z[-1]
    den=fac(n)
    for j in range(ord0,0,-1):
        a1=D*(j+n)
        if j==ord0:w=a1
        else:w*=a1
        a+=w*z[j-1]
        den*=a1
    return a*grid//den
@cache
def scalar(t):
    assert abs(t)<=6*D
    a=w=1
    for j in range(ord0,0,-1):
        w*=D*j
        a=a*t+w
    return a*grid//w
def price(U,V,low,r):
    v=(-(V+sum(r)),*reversed(r))
    pos=(0,*low)
    out=[scalar(U-sum(j*b for j,b in zip(pos,v)))]
    for _,pairs in groupby(zip(pos,v),lambda x:x[0]):
        out.append(simplex_fixed(tuple(t for j,t in pairs)))
    assert min(out)>2
    den=grid**(len(out)-1)
    return prod(o-1 for o in out)//den,-((-prod(o+2 for o in out))//den)
def insert(y,tag,a,b,v):
    if v<0:a,b=b,a
    y[tag][0]+=a*v.numerator//v.denominator
    y[tag][1]-=(-b*v.numerator)//v.denominator
def bucket():return defaultdict(lambda:[0,0])
def coeffs():
    parts={n:partitions(n)for n in (2,3,4)}
    out=bucket()
    for name,plans in tables().items():
        n=len(plans[0])-1
        for g,tab in parts[n].items():
            if sum(map(len,g))+int(name[0])<=4:continue
            base=next(iter(tab))[1]
            E=tuple(sorted(v for v,s in base))
            paths=incidence(name,plans,g)
            for rates,words in paths.items():
                store=bucket()
                for (p,early,low,U,V),w in tab.items():
                    assert tuple(sorted(a for a,l in early))==E
                    a,b=price(U,V,low,rates)
                    insert(store,0,a,b,w*h**(n-1))
                a,b=store[0]
                for H,c in words.items():
                    if c:
                        key0=tuple(sorted(H+E))
                        assert total(key0)==zero
                        insert(out,(name,key0),a,b,c)
    return out
@cache
def image(x):
    return [tuple(x[a]*s for a,s in zip(p,mask))for p in permutations(range(3))for mask in product([1,-1],repeat=3)]
@cache
def canon(H):
    val={tuple(sorted(u))for u in zip(*(image(x)for x in H))}
    if not H:return H,1
    return min(val),len(val)
@cache
def wick(x):
    if not x:return [(x,F(1))]
    a=x[0]
    rem=x[1:]
    y=[((a,)+u,v)for u,v in wick(rem)]
    if neg(a) in rem:
        i=rem.index(neg(a))
        y+=[(u,v*F(1000*rem.count(neg(a)),q(a)))for u,v in wick(rem[:i]+rem[i+1:])]
    return y
def summarize(out):
    groups=bucket()
    for (name,H),(a,b)in out.items():
        for U,t in wick(H):
            v,orb=canon(U)
            for key in {name,'N'+name[0],'all'}:
                insert(groups,(key,v),a,b,t)
    return groups
def fmt(n):
    y=str(abs(n)).zfill(22)
    return ('-' if n<0 else '')+y[:-21]+'.'+y[-21:]
unit=F(10**6,grid)
def pair0(a,b):
    denominator=grid//10**27
    return [fmt(a//denominator),fmt(-((-b)//denominator))]
def report(out,groups):
    scale=10**42
    M=F(m,1000)
    T=Counter()
    ref=defaultdict(dict)
    mu=defaultdict(lambda:[0,0])
    n=Counter()
    for (k,v),(a,b) in groups.items():
        u,d=canon(v)
        assert u==v
        w=prod(fac(l)for l in Counter(v).values())
        cell=F(1000**len(v)*w,d*prod(q(i)for i in v))
        rate=F(sum(q(i)for i in v),1000)
        cost=(max(abs(a),abs(b))*unit)**2*cell
        if v==canon(pal)[0]:
            ref[k]['four_root']=pair0(a,b)
        if not v:
            insert(mu,k,a,b,3/M**2)
        n[k]+=1
        for j,y in [(0,3/M**2),(2,6/M),(4,F(1))]:
            if not v and not j:continue
            s=cost*fac(j)*y*y/M**j
            T[k,len(v),0]+=ceil(s*scale)
            T[k,len(v),1]+=ceil(s*scale/(rate+j*M))
    def rt(z):return fmt(isqrt(z)+1)
    for k,t in n.items():
        ref[k].update(count=t,center=pair0(*mu[k]),rms=rt(sum(T[k,j,0]for j in range(7))),
                      Hminus=rt(sum(T[k,j,1]for j in range(7))),
                      rms_nonzero={j:rt(T[k,j,0])for j in range(7)if T[k,j,0]})
    assert all(0<=b-a<10**10 for a,b in groups.values())
    return dict(unit='1e-6',raw_terms=dict(Counter(k for k,v in out)),ranges=ref)
def solve():
    out=coeffs()
    groups=summarize(out)
    return report(out,groups)
if __name__=='__main__':print(json.dumps(solve(),indent=1))
