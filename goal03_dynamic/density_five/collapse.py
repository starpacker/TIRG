"""Direct equal-time Wick polynomials for both J5 groupings, in 1e-6 units."""
from time5 import *
sys.path.insert(0,str(here.parent/'cubic_control'))
sys.modules.pop('screen',None)
import quick as c
assert c.here==here.parent/'cubic_control'
from math import ceil,isqrt,prod
grid=10**20
def indices(key):return tuple(map(int,key.split(',')))
def bounds(y):return tuple(map(F,y))
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,w):return tuple(sorted((w*x[0],w*x[1])))
def base():
    data=json.loads((here/'channels.json').read_bytes())
    on={indices(k):bounds(v) for k,v in data['endpoint'].items()}
    pre={indices(k):bounds(v) for k,v in data['preparation'].items()}
    tab={indices(k):bounds(v) for k,v in data['propagated'].items()}
    terms=defaultdict(lambda:[(F(),F()),(F(),F()),defaultdict(lambda:(F(),F()))])
    for k in dict.fromkeys(legs):
        others=list(legs)
        others.remove(k)
        for p,r,d in pairs(k):
            for j,x in coeff.items():
                H=[p,r]+others+[(0,0,0)]*j
                contacts=[a for a in others if neg(a) in (p,r)]
                assert len(set(contacts))<=1
                for z in [None]+list(set(contacts)):
                    U=H.copy()
                    if z:
                        U.remove(z)
                        U.remove(neg(z))
                        h0=x*F(1000,q(z))
                        mult=contacts.count(z)
                    else:
                        h0=x
                        mult=1
                    C,P,m=terms[c.enc(U)]
                    C=add(C,mul(on[q(k),d],h0*mult))
                    P=add(P,mul(pre[q(k),d],h0*mult))
                    for a in dict.fromkeys(others):
                        rest=others.copy()
                        rest.remove(a)
                        if z and z not in rest:continue
                        S=mul(tab[q(k),q(a),d,j,q(z) if z else 0],h0)
                        C=add(C,mul(S,F(q(a),500)))
                        m[c.id0[a]]=add(m[c.id0[a]],S)
                    terms[c.enc(U)]=[C,P,m]
    return terms
def directions(terms,prep):
    # Use mu L=0 on each complete homogeneous chaos before multiplying the remaining mark.
    out=defaultdict(lambda:defaultdict(lambda:(F(),F())))
    for H,(C,P,t) in terms.items():
        assert c.mom(H)==c.zero and H
        if prep:C=add(C,P)
        w0=mul(C,F(500,c.rate(H)))
        for a,n in Counter(H).items():
            w=add(mul(w0,n),mul(t.get(a,(F(),F())),-1))
            # Rotate the distinguished leg and the undifferentiated factors jointly.
            u=H.replace(bytes([a]),b'',1)
            U,v=min((bytes(sorted(u.translate(g))),g[a]) for g in c.trans)
            out[U][v]=add(out[U][v],w)
    return out
def emit(u,v):
    tab=Counter()
    for n in range(4):
        counts=Counter(bytes(u[i] for i in p) for p in c.combinations(range(len(u)),n))
        for T,wl in counts.items():
            r=u
            for a in T:r=r.replace(bytes([a]),b'',1)
            for k in range(4-n):
                for s,y in c.vertex(v,T,k):
                    if y:tab[c.canon(r+s)]+=wl*y
    return {k:v for k,v in tab.items() if v}
def expand(terms):
    A,B=[directions(terms,m) for m in (False,True)]
    assert set(A)==set(B)
    import tempfile,pickle,zlib
    from contextlib import ExitStack
    files=64
    with ExitStack() as group:
        out=[group.enter_context(tempfile.TemporaryFile()) for _ in range(files)]
        for u,v,x,y,e in steps(A,B):
            parts=[[] for _ in out]
            for H,z in emit(u,v).items():
                parts[zlib.crc32(H)%files].append((H,z))
            for fp,l in zip(out,parts):
                if l:pickle.dump((x,y,e,l),fp,protocol=4)
        for fp in out:
            pickle.dump(None,fp)
            fp.seek(0)
            ready=defaultdict(lambda:[0,0,0])
            while True:
                part=pickle.load(fp)
                if part is None:break
                x,y,e,l=part
                for H,z in l:
                    row=ready[H]
                    row[0]+=x*z
                    row[1]+=y*z
                    row[2]+=abs(z)*e
            yield ready
def steps(A,B):
    for u,t in A.items():
        for v,(a,b) in t.items():
            l,r=B[u][v]
            x,y=a*grid//1,l*grid//1
            e=max(ceil(b*grid)-x,ceil(r*grid)-y)
            assert 0<=e<100
            yield u,v,x,y,e
def up(x):
    y=ceil(x*10**16)
    s=str(abs(y)).zfill(17)
    return ('-' if y<0 else '')+s[:-16]+'.'+s[-16:]
def lo(x):
    y=up(-x)
    return ('-' if y[0]!='-' else '')+y.lstrip('-')
def root(x):return F(isqrt(x.numerator*10**40//x.denominator)+1,10**20)
def measure(allrows):
    scale=c.B*grid
    T=10**35
    units=T
    groups=Counter()
    count=0
    center=[0,0,0]
    for ready in allrows:
        count+=len(ready)
        if b'' in ready:center=ready[b'']
        update(groups,ready,T,scale)
    return count,summary(groups,center,T,scale)
def update(groups,ready,T,scale):
    for U,row in ready.items():
        if not U:continue
        n=len(U)
        a=T*c.mul(U)*500**n
        d=scale**2*c.orbit(U)*prod(c.q[i]for i in U)
        V=c.rate(U)
        for j in (0,1):
            num=(abs(row[j])+row[2])**2*a
            groups[j,n,0]+=(num+d-1)//d
            groups[j,n,1]+=(num*500+d*V-1)//(d*V)
def summary(groups,center,units,scale):
    T=units
    report={}
    for j,key in enumerate(['inside','with_preparation']):
        x=center
        norms=[root(F(sum(y for (i,n,t),y in groups.items() if i==j and t==a),units))for a in (0,1)]
        report[key]=dict(center=[lo(F(x[j]-x[2],scale)),up(F(x[j]+x[2],scale))],
                        rms=up(norms[0]),negative=up(norms[1]),
                        negative_by_rank={n:up(root(F(groups[j,n,1],T))) for n in range(1,13)})
    return report
def run():
    terms=base()
    num=len(directions(terms,False))
    count,prices=measure(expand(terms))
    return dict(equal_time=len(terms),directions=num,orbits=count,unit='1e-6',prices=prices)
if __name__=='__main__':print(json.dumps(run(),indent=1))
