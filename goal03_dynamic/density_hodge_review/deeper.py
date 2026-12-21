"""Shift through any selected ranks up to degree four. Fixed moments only."""
from inspect_rows import *
import mass,four
from functools import lru_cache
from transfer import prices
from math import ceil
step=10**40
def bins(api):
    out={k:[defaultdict(Counter)for j in range(5)]for k in ('P','K')}
    def add(tag,V,size,cnum,den):
        if not cnum:return
        d=len(V)
        a=ceil(size*fac(d)*step*cnum**2/(den*mul(V)))
        level=out[tag][d]
        for l,m,n in mass.hist(V):level[l][m]+=a*n
    for j,(W,size)in enumerate(reps()):
        d=len(W)-1
        rates={z:int(hd.q[z]*500)for z in W}
        u=sum(rates[z]for z in W)
        den=prod(hd.q[z]for z in W)
        r={}
        for z in set(W):
            v=list(W);v.remove(z)
            b=(ct.c_int64*2)()
            assert not api.inspect(index[neg(z)],bytes(index[k]for k in v),d,b)
            r[z]=tuple(b)
        p=abs(sum(rates[z]*r[z][0]for z in W))+sum(rates[z]*r[z][1]for z in W)
        full=u*fac(d)*upstream.scale
        for z in r:
            v=list(W);v.remove(z)
            H=den/hd.q[z]
            add('P',tuple(v),size,F(p,full),H)
            for a in r:
                if z==a:continue
                L=v.copy();L.remove(a)
                n=(abs(r[z][0]-r[a][0])+r[z][1]+r[a][1])*500*d
                add('K',tuple(L),size,F(n,full),H/hd.q[a])
        if j%512==0:mass.hist.cache_clear()
    return {tag:[[[[list(p),x]for p,x in sorted(b[l].items())]for l in range(d+1)]for d,b in enumerate(y)]
            for tag,y in out.items()}
def setup():
    data=read('density_hodge_product/bins')
    x=data['scale']**2
    B=[[{tuple(v):F(n,x*comb(d,l)*o)for v,n,o in j}for l,j in enumerate(y)]for d,y in enumerate(data['bins'])]
    p=home/'higher.json'
    if '--rebuild'in sys.argv:
        with upstream.library()as lib:
            g=bins(lib)
        if not p.exists():
            with p.open('x')as f:json.dump(g,f,separators=(',',':'));f.write('\n')
        else:assert g==json.loads(p.read_bytes())
    g=json.loads(p.read_bytes())
    J={k:[[{tuple(v):F(n,12*step*mass.orbits(tuple(v)))for v,n in j}for j in y]for y in t]for k,t in g.items()}
    N={p:mass.orbits(p)for field in [B,*J.values()]for y in field for j in y for p in j}
    return B,J,N
def calc():
    B,J,N=setup()
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    h=read('density_hodge_second/first')
    initial=read('density_hodge_second/checked')
    def sub(T,ok):return [v if ok(d)else [{}for _ in v] for d,v in enumerate(T)]
    def price(T,moment=4):
        L=four.fourth(T,N)
        z=sum(fac(d)*x[0].get(hd.O,F())for d,x in enumerate(T))
        if moment==2:return ur(z+sig*ur(sum(L[1:])))
        b=four.transfer(T,four.transfer(T,list(map(ur,L))))
        return ur(ur(sum(L)+sig*ur(sum(t*t for t in b))))
    A=F(h['H']['op_L4'])+F(initial['K']['L4'])*ur(F(1,2))
    C=F(h['C']['L4'])+F(initial['P']['L4'])
    pk=F(read('density_hodge_product/checked')['PK'])
    out=[]
    for chosen in [(0,1),(0,1,2),(0,1,3),(0,1,4),(0,1,2,3),(0,1,2,3,4)]:
        G=sub(B,lambda n:n not in chosen)
        E=sub(J['P'],lambda n:n in chosen)
        K=sub(J['K'],lambda n:n+1 in chosen)
        Y=price(G,2)
        P4=price(E);K4=price(K)
        fee=pk+Y+P4*A+ur(F(1,2))*(C+P4)*K4
        out.append(dict(removed=list(chosen),Xleft=fmt(Y),P4=fmt(P4),K4=fmt(K4),Q=fmt(fee)))
    return out
if __name__=='__main__':
    y=calc();print(json.dumps(y,indent=1))
    p=home/'deeper.json'
    if '--store'in sys.argv:
        with p.open('x')as t:json.dump(y,t,indent=1);t.write('\n')
    else:assert y==json.loads(p.read_bytes())
