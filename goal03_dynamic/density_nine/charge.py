"""Joint signed physical prices, in units of 1e-6, for the 9/5 and 10/6 sectors."""
from kernel9 import *
from math import prod,lcm
from static import components
from response import c,defect,slots,state
sys.path.insert(0,str(here.parent/'density_five'))
import price as pr
from summary import mark,rate_bounds,read,out
assert pr.basepath==here.parent/'density_five'
assert pr.grid==10**28 and pr.ms==ms
odd=(1,3,5)
even=(0,2,4,6)
cases={'nine':odd,'joint':tuple(range(7)),'six':even}
@cache
def gram(A,grp):
    rows=[defect(bytes(sorted(A+bytes([c.Z])*n)))for n in range(7)]
    fold=state((z for r in rows for z in r),grp)
    compressed=defaultdict(Counter)
    for j,row in enumerate(rows):
        for q,x in row.items():compressed[fold[q]][j]+=x
    dist=Counter()
    for (w,t),u in compressed.items():
        den=prod(c.q[i]for i in w)*t
        fac=c.mul(w)*500**len(w)
        for i,x in u.items():
            if x:
                for j,y in u.items():
                    if y and j<=i:dist[len(w),den,i,j]+=x*y*fac
    ans=Counter()
    for (n,d,i,j),x in dist.items():ans[n,i,j]+=F(x,d)
    grid=10**48
    return {tag:(v*grid)//(c.B**2) for tag,v in ans.items() if v},grid

def norms(raw,rows,channels):
    table,gg=raw
    L=10**27
    width=33
    pp={}
    for (k0,d,n,b),x,e in rows:
        assert (k0,d,b)==(0,0,0)
        if n not in channels:continue
        assert len(x)==width
        scale=WICK[n]*10**6*L/pr.grid
        pp[n]=[z*scale.numerator//scale.denominator for z in x],ceil(scale*e)+1
    assert len(pp)==len(channels)
    G=defaultdict(lambda:[0]*width)
    for (n,i,j),g in table.items():
        if i not in pp or j not in pp:continue
        v,a=pp[i];w,b=pp[j]
        r=G[n]
        mul=1 if i==j else 2
        for l,(x,y) in enumerate(zip(v,w)):
            r[l]+=mul*(g*x*y+abs(x*y)+(abs(g)+1)*(a*abs(y)+b*abs(x)+a*b))
    den=gg*L*L
    assert all(min(y)>=0 for y in G.values())
    return {n:[F(ceil(F(x*pr.grid,den)),pr.grid) for x in v]for n,v in G.items()}

def view(tag):
    i,e,j=tag
    typ=pr.K.index(i)
    w=list(k.rates)
    w.remove(i)
    rem=[]
    for q,x in e:
        w.remove(q)
        rem.append((pr.K.index(q),x))
    rem+= [(pr.K.index(q),-1)for q in w]
    A,E,grp=j6.view(typ,tuple(sorted(rem)))
    assert len(A)+len(e)==3 and len(A)>0
    return A,grp

def dynamic():
    meta=read('density_nine/packet')
    assert meta['degree']==32 and meta['grid']==pr.grid
    U=read('density_propagate/checked')['U']
    units={name:[[F()for i in range(3)]for j in range(3)]for name in cases}
    audit=[]
    for tag,rows in meta['pieces']:
        i,e,j=tag
        e=tuple(map(tuple,e))
        typ=pr.K.index(i)
        A,grp=view(tag)
        matrix=gram(A,grp)
        options=[[(F(1,2),F(1))],[(F(1,4),F(1))],[(F(1,2)-F(1,int(s)),F(b)) for s,b in U[typ].items()if int(s)>=6]]
        row={}
        for name,channels in cases.items():
            X=norms(matrix,rows,channels)
            results=[pr.choose(X,i,e,j,opt) for opt in options]
            for l,(y,deg) in enumerate(results):units[name][l][typ]+=y
            row[name]=[[out(y),deg]for y,deg in results]
        audit.append([tag,row])
    return dict(units={name:[[out(v)for v in row]for row in X]for name,X in units.items()},pieces=audit)

@cache
def factors(n):
    word,q,Y,P=components(n)
    data=read('density_nine/channels')
    C=list(map(F,data['endpoint']['9' if n%2 else '6']))
    S=[list(map(F,data['propagated'][str(i)+','+str(n)])) for i in k.rates[:3]]
    common=[(C[i]+sum(F(c.q[v],250)*z[i]for v,z in zip(slots,S)))/q for i in (0,1)]
    cn=WICK[n]
    return [(cn*common[0],cn*common[1],P)]+[(-cn*b,-cn*a,d) for (a,b),d in zip(S,Y)]

def static(channels):
    rows=sum((factors(n)for n in channels),[])
    den=lcm(*(v.denominator for a,b,d in rows for v in (a,b)))
    stat=Counter();err=Counter()
    for a,b,d in rows:
        assert b>=a
        lower=int(a*den)
        width=int((b-a)*den)
        for H,x in d.items():
            key=c.canon(H)
            stat[key]+=lower*x
            err[key]+=width*abs(x)
    den*=c.B
    raw=Counter()
    for H,u in stat.items():
        if not H:continue
        f=(abs(u)+err[H])**2*c.mul(H)*500**len(H)
        g=prod(c.q[v]for v in H)*len({bytes(sorted(H.translate(t)))for t in c.trans})
        raw[g,c.rate(H)]+=f
    rms=sum(F(f,g) for (g,rate),f in raw.items())/(den**2)
    sob=sum(F(f*500,g*rate) for (g,rate),f in raw.items())/(den**2)
    return dict(center=[out(F(stat[b'']-err[b''],den),False),out(F(stat[b'']+err[b''],den))],
        rms=out(pr.root(rms)),sobolev=out(pr.root(sob)),orbits=len(stat))
def total(v):
    data={}
    for key,channels in cases.items():
        s=static(channels)
        u=[list(map(F,row))for row in v['units'][key]]
        results={}
        for band in (133,144):
            sig,E,Z,wt=rate_bounds(band)
            fees=mark(u,band)
            fees['static']=min(sig*F(s['rms']),pr.root(E)*F(s['sobolev']))
            y=sum(fees.values())
            results[band]=dict(costs={name:out(x)for name,x in fees.items()},
                interval=[out(F(s['center'][0])-y,False),out(F(s['center'][1])+y)])
        data[key]=dict(static=s,bands=results)
    return dict(unit='1e-6',dynamic_only=True,**data)
if __name__=='__main__':
    v=dynamic()
    record('dynamic',v)
    result=total(v)
    record('prices',result)
    print(json.dumps(result,indent=1))
