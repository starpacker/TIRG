"""The first non-gradient shell of the third Hodge step is a linear two-form."""
from deeper import *
from functools import cache
def make():
    # Reconstruct l(a,k) and its radius in units 2^-52, with no denominators except Lambda.
    rows={}
    with upstream.library()as api:
        for W,m in reps():
            if len(W)!=3:continue
            raw={}
            for z in set(W):
                inp=list(W);inp.remove(z)
                word=bytes(index[i] for i in inp)
                b=(ct.c_int64*2)()
                assert not api.inspect(index[neg(z)],word,2,b)
                raw[z]=tuple(b)
            for i,z in enumerate(W):
                for j,a in enumerate(W):
                    if i==j:continue
                    V=raw[z][0]-raw[a][0],(raw[z][1]+raw[a][1]) if z!=a else 0
                    for g in group:
                        loc=g[index[a]],g[index[neg(z)]]
                        assert loc not in rows or rows[loc]==V
                        rows[loc]=V
    assert len(rows)==7009
    return [[i,j,*v]for (i,j),v in sorted(rows.items())]
def load():
    p=home/'linear.json'
    if '--rebuild'in sys.argv:
        z=make()
        if not p.exists():
            with p.open('x')as f:json.dump(z,f,separators=(',',':'));f.write('\n')
        else:assert z==json.loads(p.read_bytes())
    L={}
    for i,j,x,e in json.loads(p.read_bytes()):
        a=vectors[i];k=vectors[j]
        den=upstream.scale*(hd.q[a]+hd.q[k]+hd.q[hd.sub(k,a)])
        L[a,k]=F(x,den),F(e,den)
    assert all(L[neg(k),neg(a)]==(-x,e)for (a,k),(x,e) in L.items())
    return L
def product_bins():
    table=load()
    @cache
    def contracted(k,d):
        for a,b in hd.pairs(k):
            assert (a,k) in table
        if not d:
            assert k==hd.O
            return tuple((a,hd.e1/hd.q[b])for a,b in hd.pairs(k))
        if d==1:
            return ((hd.O,hd.e0),)+tuple((a,2*hd.g(a,neg(b),k)/hd.q[b]) for a,b in hd.pairs(k))
        if d==2:return tuple((a,-1/(2*hd.q[b]))for a,b in hd.pairs(k))
        return ()
    @cache
    def fixed(k,d):
        if d>=3:return F(),F()
        return sum(table[a,k][0]*x for a,x in contracted(k,d)),sum(table[a,k][1]*abs(x) for a,x in contracted(k,d))
    def upper(k,R):
        d=len(R)
        x,e=fixed(k,d)
        if d>=2:
            for i,c in enumerate(R):
                a=hd.sub(k,c)
                if a not in hd.K:continue
                z,r=table[a,k]
                if d==2:w=hd.e1/2
                elif d==3:w=hd.g(a,R[i-1],R[i-2])/3
                else:w=F(-1,24)
                x+=z*w;e+=r*abs(w)
        return abs(x)+e
    b=[[Counter()for j in range(d+1)]for d in range(5)]
    for i,(W,size) in enumerate(reps()):
        d=len(W)-1
        den=prod(hd.q[t]for t in W)
        for z in set(W):
            L=list(W);L.remove(z)
            a=ceil(fac(d)*step*size*hd.q[z]*upper(neg(z),L)**2/(mul(L)*den))
            for j,p,t in mass.hist(tuple(L)):b[d][j][p]+=a*t
        if i%512==0:mass.hist.cache_clear()
    B=[[{p:F(t,12*step*mass.orbits(p))for p,t in row.items()}for row in group]for group in b]
    N={p:mass.orbits(p)for layer in B for row in layer for p in row}
    v2=sum(fac(d)*x[0][hd.O] for d,x in enumerate(B))
    u=four.fourth(B,N)
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    return v2,sum(u[1:]),ur(v2+sig*ur(sum(u[1:])))
def evaluate():
    v2,var,fee=product_bins()
    p=read('density_hodge_review/deeper')[1]
    p4=F(p['P4']);k4=F(p['K4'])
    P=F(read('density_hodge_second/checked')['P']['L4'])
    K=F(read('density_hodge_second/checked')['K']['L4'])
    H=F(read('density_hodge_second/first')['H']['op_L4'])
    Q=F(p['Xleft'])+fee+p4*H+ur(F(1,2))*(P+p4)*(K+k4)
    return dict(gaussian2=fmt(v2),variance=fmt(var),CK3=fmt(fee),Q=fmt(Q),L4_shift_total=fmt(P+p4))
if __name__=='__main__':
    a=evaluate();print(json.dumps(a,indent=1))
    p=home/'shift.json'
    if '--store'in sys.argv:
        with p.open('x')as f:json.dump(a,f,indent=1);f.write('\n')
    else:assert a==json.loads(p.read_bytes())
