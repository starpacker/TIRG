"""Transfer the merged time histories back to the earliest residual, using all four Wick orders."""
from response import *
import pilot as p
k=p.a
sys.path.insert(0,str(here.parent/'five_signed'))
orig=sys.modules.pop('screen',None)
sys.modules.pop('kernel')
import transport as t
sys.modules['kernel']=k
if orig is not None:sys.modules['screen']=orig
assert t.home==here.parent/'five_signed' and t.h==k.h
h=k.h
def rate(rem,n):
    return sum(k.rates[i]for i,r in rem if r==-1)+2974*n
def cap(rem,l):
    return tuple(sorted((i,-1 if r>l else r)for i,r in rem))
def send(old):
    res=defaultdict(lambda:defaultdict(Counter))
    for (i,rem,j),row in old.items():
        R=k.rates[i]+sum(k.rates[a]for a,r in rem if r==0)
        mid=[(k.rates[a],r)for a,r in rem if r>0]
        ell=min((r for a,r in mid),default=0)
        if mid:bare=t.unweight(row,R)
        for n in dn:
            nu=rate(rem,n)
            for l in range(ell,j+1):
                v=nu+sum(a for a,r in mid if r>l)
                T=-nu*(j-l)-sum(a*(r-l)for a,r in mid if r>l)
                x=t.take(row,nu,T,v,l==j)
                t.merge(res[i,cap(rem,l),l][n],x,h)
            for l in range(ell):
                v=nu+sum(a for a,r in mid)
                T=-nu*(j-l)-sum(a*(r-l)for a,r in mid)
                x=t.take(bare,nu,T,v,False)
                y=res[i,cap(rem,0),l][n]
                if R!=v:
                    m=h*F(R,R-v)
                    t.merge(y,x,m)
                    t.merge(y,x,-m,v-R,(R-v)if l==ell-1 else 0)
                else:
                    t.merge(y,x,h*F(R,k.D))
                    if l==ell-1:
                        for (a,b,jj),c0 in x.items():y[a,b,jj+1]-=c0*h*F(R,k.D)
    return {tag:{n:{y:v for y,v in row.items()if v}for n,row in rows.items()}for tag,rows in res.items()}
def build():
    C,_,M,E=k.drift(p.data6())
    assert not M.keys() & E.keys()
    old={**M,**E}
    hist=send(old)
    S=defaultdict(Counter)
    test=defaultdict(Counter)
    for (i,rem,j),x in old.items():
        for u,v in t.integral(x).items():
            for n in dn:test[i,n][u]-=v
    for (i,rem,j),rows in hist.items():
        for n,x in rows.items():
            if j==0:
                for (u,a,b),v in x.items():
                    if b==0:
                        S[i,n][u]+=v/h
                        test[i,n][u]+=v/h
            for u,v in t.integral(x).items():test[i,n][u]+=v*F(rate(rem,n),1000)
    assert len(test)==12 and all(not any(x.values()) for x in test.values())
    return t.integral(C),S,hist
def view(i,rem):
    A=bytes(sorted(slots[j]for j,r in rem if r==-1))
    E=[bytes(sorted(slots[j]for j,r in rem if r==u))for u in sorted(set(r for j,r in rem if r>=0))]
    grp=tuple(g for g in c.trans if g[slots[i]]==slots[i] and all(bytes(sorted(w.translate(g)))==w for w in E))
    return A,E,grp
if __name__=='__main__':
    C,S,data=build()
    print('static',float(t.enclose(C)[0]),len(data))
    print({key:float(t.enclose(x)[0]) for key,x in S.items()})
    print('count',len({(a,grp)for i,rem,j in data for a,E,grp in [view(i,rem)]}))
    print('drift fees',[(aa,float(bb))for aa,bb in t.g.ph.force().items()])
    print('TBO',tuple(max(abs(u[l])for x in data.values()for row in x.values()for u in row)for l in range(3)))
