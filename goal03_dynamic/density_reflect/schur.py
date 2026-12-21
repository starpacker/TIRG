"""Schur envelope for the total reflected multiplier. Inputs are ranks and complete-word bins."""
from counts import *
from itertools import chain
GRID=10**10
def box(m,n,shift=None,camera_only=False):
    """Each entry means a product of two disjoint-slice norms with one integer bound."""
    entries=[]
    for d in range(4):
        for s in range(d+1):
            if m+d-2*s!=n:continue
            for x,t,c in product(range(m-s+1),range(d-s+1),range(s+1)):
                ell=m-s
                ps=F(comb(s,c)*comb(ell,x),comb(m,c+x))
                py=F(comb(d-s,t)*comb(ell,x),comb(n,t+x))
                k0=ps*py*scale(m,d,s)
                mats=defaultdict(Counter)
                for (p,z),rows in kernels(d,s,t,c).items():
                    if not camera_only or z==1:mats[p,int(bool(z))].update(rows)
                for (p,z),rows in mats.items():
                    j=x+c+z
                    if j<(2 if shift is None else 1):continue
                    if shift is None:
                        lo=max(x,minenergy(x,p))
                        lo+=(lo-sq(p))%2
                    else:
                        # Minimize over all signed permutations of p by a
                        # coordinatewise absolute lower bound and convex sorting.
                        lo=max(x,minenergy(x,tuple(i-k for i,k in zip(rep(shift),p))))
                        lo+=(lo-sq(p)-sq(shift))%2
                    for (e,b),v in rows.items():
                        if not v:continue
                        assert e%2==b%2==sq(p)%2
                        w=v*k0*500*GRID**2
                        for h in range(lo,9*x+1,2):
                            value=isqrt(w.numerator//(w.denominator*(1487*n+4500*(h+b))))+1
                            # Source slice: fixed d,s,c, with marked status z and surviving h,p.
                            a=(j,h+e,z)
                            g=(x+t,h+b)
                            entries.append((a,g,d,c,t,(h,p),value))
    return entries
def collapse(group):
    cost=Counter()
    for (part,i),by in group.items():cost[i]+=max(by.values())
    return cost
def charges(m,entries,V,gradient=False):
    """V positive trial by (nonzero_count, total_kinetic, 0/1 for nonzero output).
    Missing input groups are excluded. For such a weight plan the source must vanish
    in all excluded groups. Check this explicitly in apply()."""
    items=[e for e in entries if e[0]in V]
    outer=defaultdict(Counter)
    for a,g,d,c,t,hp,w in items:
        assert type(V[a])is int and V[a]>0
        outer[(d,t),g][hp]+=w*V[a]
    omega=collapse(outer)
    inner=defaultdict(Counter)
    for a,g,d,c,t,hp,w in items:
        inner[(d,c),a][hp]+=w*omega[g]
    U=collapse(inner)
    sqcost={}
    for j,K,z in V:
        if z:continue
        u=F(U[j,K,0],V[j,K,0]);v=F(U[j,K,1],V[j,K,1])
        r=(m+1-j)*q0/rate(m+1,K)
        bound=4*r*(1-r)
        assert 0<=bound<=1
        if gradient:sqcost[j,K]=(v+r*(u-v))/GRID**2
        else:sqcost[j,K]=(v+max(0,u-v)*bound)/GRID**2
    return sqcost
def support(m,kinetic=None):
    return [(j,t)for j in range(2,m+2)for t in range(j+j%2,9*j+1,2)
            if kinetic is None or t in kinetic]
def trial(m,kinetic=None,zero=2):
    return {(j,k,u):(10 if u else zero)for j,k in support(m,kinetic)for u in [0,1]}
def nearest(m,s):
    return 2*round((m*s-(m+1)*2.974)/18)
def study(full=False):
    out={}
    for m in (range(5,10) if full else range(3,8)):
        ex=[nearest(m,s)for s in (30,40,50)]
        out[m]={}
        for n in range(m-3 if full else 6,m+4):
            entries=box(m,n)
            sets={}
            for tag,sel in [('all',None),('mix',set(ex))]+[(str(i),{i})for i in ex]:
                V=trial(m,sel)
                ans=charges(m,entries,V)
                sets[tag]=dict(upper=ceil6(root(max(ans.values()))),weights={str(j)+','+str(K):ceil6(root(y))for (j,K),y in ans.items()})
            out[m][n]=dict(terms=len(entries),**sets)
            print(m,n,len(entries),[float(x['upper'])for x in sets.values()],flush=True)
    return out
def apply(m,n,E,weighted=False):
    """E[(j,K)] = exact rational upper of vector L2 squared, summed after averaging.
    Complete count j includes the marked slot. K excludes the factor 9.
    Return rational upper for degree n output H^-1 squared."""
    assert all(type(x)in (F,int) and x>=0 for x in E.values())
    assert set(E)<=set(support(m))
    if not E:return F()
    V={}
    for (j,K),y in E.items():
        if y:
            t=ceil(root(y)*10**10)if weighted else 1
            V[j,K,0]=2*t
            V[j,K,1]=10*t
    if not V:return F()
    c=charges(m,box(m,n),V)
    return sum(x*c[j,K] for (j,K),x in E.items()if x)
if __name__=='__main__':
    full='--full'in sys.argv
    table=study(full)
    path=here/('extended.json' if full else 'schur.json')
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as t:json.dump(table,t,separators=(',',':'));t.write('\n')
    else:assert json.loads(json.dumps(table))==json.loads(path.read_bytes())
