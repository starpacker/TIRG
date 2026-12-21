"""Four-vertex contraction bound after simultaneous parity cuts on all six edges."""
from block import *
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from functools import cache
def entries(cam,tag):
    with np.load(here0/f'{cam}_{tag}.npz')as f:
        table={k:integers(f[k])for k in f}
    sub={int(g):np.array(t,object)for g,t in json.loads(gzip.decompress((here0/f'{cam}_{tag}3.gz').read_bytes())).items()}
    with np.load(here0/f'{cam}_{tag}4.npz')as f:tail={int(k[1:]):integers(f[k])for k in f}
    @cache
    def at(a,b,r,e,t,g):
        off=a-r;rgt=b-r
        x=min(e,off-e);y=min(t,rgt-t)
        assert 0<=x<=off and 0<=y<=rgt
        if r>=4:return tail[g][r-4,3*off+e,3*rgt+t]
        if r==3:
            f=lambda d:slice(*{3:(0,1),4:(1,2),5:(2,10),6:(10,18)}[d])
            src=sub[g][:,f(a),f(b)]
            raw=np.zeros((8,8,8),object)
            for z,p,q in np.ndindex(src.shape):
                u=p if x else 0
                v=permute(inverse(g),q)if y else 0
                raw[z,u,v]+=src[z,p,q]
            norm=(1 if x else max(1,off))*(1 if y else max(1,rgt))
            assert not (raw%norm).any()
            raw//=norm
        else:
            i=cols[r].index((a,x));j=cols[r].index((b,y))
            raw=table[f'a{g}_{r}'][i,j]
        z,p,q=np.indices((8,8,8))
        if e>x:p^=z
        if t>y:q^=z
        return raw[z,p,q]
    return at
def graph_indices():
    U,V,Z=np.indices((8,8,8))
    W=U^V;X=V^Z;Y=U^V^Z
    return U,V,W,X,Y,Z
def bound(cam,tag):
    pp=entries(cam,tag)
    U,V,W,X,Y,Z=graph_indices()
    cost=Counter();count=Counter();nonzero=Counter()
    for g,cnt in Counter(orientations().values()).items():
        T=np.array([permute(g,k)for k in range(8)])
        other=(T[Z],T[V],T[W])
        for n,t,h,x,y in G['graphs']():
            a,b,i=h[0];d,e,s=h[1]
            j=x[0][2];m=x[1][2];k=y[0][2];l=y[1][2]
            for q in (h,x,y):
                assert all(q0 in range(2,7)for z in q for q0 in z[:2])
            z=pp(a,b,i,j,l,0)[U,V,X]*pp(d,e,s,j,k,0)[other]
            z=np.minimum(z,pp(a,d,j,i,s,g)[V,U,Z]*pp(b,e,m,i,s,g)[Y,U,Z])
            z=np.minimum(z,pp(a,e,k,i,s,g)[W,U,Z]*pp(b,d,l,i,s,g)[X,U,Z])
            total=0
            for q in z.flat:
                if q:
                    assert isinstance(q,int)and q>0
                    total+=1+isqrt(q-1)
            cost[n]+=cnt*total
            count[n]+=cnt
            nonzero[n]+=cnt*np.count_nonzero(z)
    pp.cache_clear()
    assert sum(count.values())==48*576
    raw={n:F(16*cost[n],48*M.ff**4)for n in range(8,13)}
    prev=G['load']('density_hist_gram/checked4')[cam][tag]
    low=Counter()
    for word,m,v,e,a in G['load']('density_hist_eight/'+cam)[tag]:
        H=bytes.fromhex(word)
        low[len(H)]+=F(16*M.fact(H)*a*a,10**36*m)
    fmt=G['up']
    assert all(raw[n]<=F(prev['raw'][n-8])+F(1,10**24)for n in raw)
    high={n:raw[n]-low[n]for n in raw}
    assert min(high.values())>0
    def show(x):return [fmt(t)for t in x.values()]
    return dict(raw=show(raw),high=show(high),high_total=fmt(sum(high.values())),previous=prev['high_total'],
                graph_count=[count[n]for n in raw],positive_sectors=[int(nonzero[n])for n in raw])
if __name__=='__main__':
    data={}
    for cam in 'AB':
        if ('A'in sys.argv or 'B'in sys.argv)and cam not in sys.argv:continue
        data[cam]={}
        for tag in ('minus','plus'):
            if ('minus'in sys.argv or 'plus'in sys.argv)and tag not in sys.argv:continue
            start=time.process_time()
            v=bound(cam,tag)
            print(cam,tag,v['high_total'],v['previous'],time.process_time()-start,flush=True)
            data[cam][tag]=v
    if len(sys.argv)==1:
        p=here0/'checked.json'
        if p.exists():assert data==json.loads(p.read_bytes())
        else:
            with p.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
