"""Spot-check real output words backwards with rational signed slot factors."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_oct_check'))
from independent import *
def tag(H):
    return (len(H)<<56)+sum(x<<(7*i)for i,x in enumerate(reversed(H)))
@cache
def key(H):
    R={g:bytes(sorted(H.translate(g)))for g in G}
    h=min(R.values())
    return tag(h),h,[g for g,v in R.items()if v==h]
def read(path):
    src=np.memmap(path,mode='r',dtype='<u8,10<f8')
    perm=np.argsort(src['f0'])
    ids=src['f0'][perm]
    assert np.all(ids[1:]>ids[:-1])
    @cache
    def at(H,x):
        # Per original orientation. Sum over the maps to canonical, divide by 48.
        k,h,maps=key(H)
        j=ids.searchsorted(np.uint64(k))
        if j==len(ids)or ids[j]!=k:return F()
        w=src[perm[j]]['f1']
        return sum(F(float(w[0]-w[1+h.index(g[x])]+w[-1]))for g in maps)/48
    return at
def incoming(O,t):
    c1=F('1.974')-F('.824')**2/2-sum(F(250,b)for b in q)
    R=[F()for _ in range(4)]
    R[3]=c1*sum(t(O,x)for x in O)
    for j in [2,3]:
        for A in sorted(set(combinations(O,j))):
            U=O
            for x in A:U=U.replace(bytes([x]),b'',1)
            p=total(A);d=num.get(p)
            v=F(factorial(j),multi(A))
            if d is not None:
                H=bytes(sorted((*U,d)))
                a=t(H,d)*H.count(d)
                if j==3:R[0]-=v*a/6
                else:
                    dot=sum(r*s for r,s in zip(V[A[0]],V[A[1]]))
                    R[1]-=v*a*(F('.412')+F('.18')*dot)
            if j==2:
                for B in pair()[p]:
                    H=bytes(sorted((*U,*B)))
                    for x,y in set(permutations(B)):
                        a=t(H,x)*H.count(x)*(H.count(y)-(x==y))
                        R[2]-=v*a*F(250,q[y])
    return [c*len(orbit(O))for c in R]
def run(d):
    e=config('density_exact_end/eight')
    for name,h in zip(['gradientB','b8','terminal8'],['source','basis','sha256']):
        assert digest(d/name)==e[h]
    b=np.memmap(d/'b8',mode='r',dtype='8u1,i4,u2,u1,u1')
    y=np.memmap(d/'terminal8',mode='r',dtype='<f8')
    t=read(d/'gradientB')
    rows={}
    for i in [0,300,1446,257053,312350,1111111,8111111,14521111,31000000,31051682,31142205,31142226,31142227]:
        O=bytes(b[i]['f0'])
        assert total(O)==Z and O==min(orbit(O)) and multi(O)==b[i]['f2']
        a=incoming(O,t)
        diff=abs(sum(a)-F(float(y[i])))
        assert diff<F('1e-11')*(1+sum(map(abs,a)))
        rows[str(i)]=dict(h=O.hex(),by_origin=list(map(str,a)),float8=float(y[i]),error=float(diff))
    assert all(any(F(r['by_origin'][j])for r in rows.values())for j in range(4))
    return rows
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
