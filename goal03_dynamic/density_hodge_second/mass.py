"""Orbits and exact Gaussian second moments, each array has all output components."""
from forms import *
from functools import cache
scale=10**38
def label(x):return tuple(sorted(map(abs,x)))
@cache
def multi(h):
    return prod(fac(a) for a in Counter(h).values())
@cache
def hist(H):
    # Oriented subset momentum, aggregated in the cubic orbit.
    out=[]
    for l in range(len(H)+1):
        xs=Counter(label(_sum(H,J)) for J in combinations(range(len(H)),l))
        for j,t in xs.items():out.append((l,j,t*12//comb(len(H),l)))
    return out
def _sum(H,J):return tuple(sum(H[i][j]for i in J)for j in range(3))
def orbits(p):
    return fac(3)*2**sum(x!=0 for x in p)//multi(p)
def split():
    B={'P':[defaultdict(Counter)for d in range(5)],'K':[defaultdict(Counter)for d in range(4)]}
    g=Counter();z=Counter()
    counts=Counter()
    def add(tag,H,value,size,den):
        d=len(H)
        a=size*fac(d)*value**2/(den*multi(H))
        z[tag,d]+=fac(d)*a
        if not a:return
        n=-((-a*scale)//1)
        for l,j,t in hist(H):B[tag][d][l][j]+=n*t
    for W,size in reps():
        n=len(W);d=n-1
        p,A,Lam=slots(W)
        den=prod(hd.q[i]for i in W)
        counts[n]+=size
        for z0 in A:
            r=list(W);r.remove(z0)
            den0=den/hd.q[z0]
            g[d]+=size*fac(d)**2*A[z0]**2/(den0*multi(tuple(r)))
            add('P',tuple(r),p,size,den0)
            for a in A:
                if a==z0:continue
                t=r.copy();t.remove(a)
                m=d*(A[z0]-A[a])/Lam
                add('K',tuple(t),m,size,den0/hd.q[a])
        if d:
            assert all(sum(hd.q[i]*(A[z0]-A[i])/Lam for i in W)==A[z0]-p for z0 in A)
    assert sum(g.values())<=F(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    out={}
    for tag,v in B.items():
        for d,b in enumerate(v):
            T=sum(b[0].values())
            assert all(sum(b[l].values())==T for l in range(d+1))
            assert z[tag,d]<=F(fac(d)*T,12*scale)<=z[tag,d]+F(1,10**29),(tag,d,float(F(fac(d)*T,12*scale)-z[tag,d]))
        out[tag]=dict(by=[str(z[tag,d])for d in range(len(v))],total=str(sum(z[tag,d]for d in range(len(v)))),
               bins=[[[[list(p),n,orbits(p)]for p,n in sorted(b[l].items())] for l in range(d+1)]for d,b in enumerate(v)])
    out['scale']=12*scale
    out['counts']={str(k):counts[k]for k in sorted(counts)}
    return out
if __name__=='__main__':
    data=split()
    for tag in 'PK':
        print(tag,[float(F(x))for x in data[tag]['by']],float(F(data[tag]['total'])))
    p=here/'bins.json'
    if '--store' in sys.argv:
        with p.open('x')as t:json.dump(data,t,separators=(',',':'));t.write('\n')
    else:assert data==json.loads(p.read_bytes())
