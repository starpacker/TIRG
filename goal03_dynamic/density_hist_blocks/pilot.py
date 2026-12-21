from block import *
from collections import Counter
from functools import lru_cache
def estimate(cam='A',tag='minus',limit='6'):
    c=G['contractions'](here/(cam+'_'+tag+'.gz'),cam,tag,True)
    with np.load(here0/f'{cam}_{tag}.npz')as f:table={k:integers(f[k]).astype(float) for k in f}
    t3=here0/f'{cam}_{tag}3.gz'
    lim=2
    if t3.exists()and int(limit)>=3:
        lim=3
        T3={int(g):np.asarray(b,float)for g,b in json.loads(gzip.decompress(t3.read_bytes())).items()}
        if int(limit)>=6 and (here0/f'{cam}_{tag}4.npz').exists():
            lim=6
            with np.load(here0/f'{cam}_{tag}4.npz')as f:tail={int(k[1:]):integers(f[k]).astype(float)for k in f}
    @cache
    def pp(a,b,r,e,t,g):
        if r>=4:
            den=fac(a)*fac(b)*comb(a,r)*comb(b,r)*comb(a-r,e)*comb(b-r,t)*M.ff**4
            return tail[g][r-4,3*(a-r)+e,3*(b-r)+t]/den
        if r==3:
            f=lambda d:slice(*{3:(0,1),4:(1,2),5:(2,10),6:(10,18)}[d])
            den=fac(a)*fac(b)*comb(a,3)*comb(b,3)*max(1,a-3)*max(1,b-3)*M.ff**4
            y=T3[g][:,f(a),f(b)]/den
            out=np.zeros((8,8,8))
            for z,p,q in np.ndindex(y.shape):
                xx=p if e else 0
                zz=permute(inverse(g),q) if t else 0
                if e==a-r:xx=z
                if t==b-r:zz=z
                if e==2 and a==6:xx^=z
                if t==2 and b==6:zz^=z
                out[z,xx,zz]+=y[z,p,q]
            return out
        i=cols[r].index((a,min(e,a-r-e)));j=cols[r].index((b,min(t,b-r-t)))
        den=fac(a)*fac(b)*comb(a,r)*comb(b,r)*comb(a-r,e)*comb(b-r,t)*M.ff**4
        x=table[f'a{g}_{r}'][i,j]/den
        z,u,v=np.indices((8,8,8))
        if 2*e>a-r:u^=z
        if 2*t>b-r:v^=z
        return x[z,u,v]
    total=Counter()
    raw=Counter()
    alt=Counter()
    tests=Counter()
    U,V,Z=np.indices((8,8,8));W=U^V;X=Z^V;Y=U^X
    for n,t,h,x,y in G['graphs']():
        a,b,i=h[0];d,e,s=h[1]
        j=x[0][2];m=x[1][2];k=y[0][2];l=y[1][2]
        def mean(v):
            return float(v if isinstance(v,F)else sum(v,F())/48)
        pooled=[]
        local=[float(c(*h[0])[0]*c(*h[1])[0])]*48
        for pair in (x,y):
            a1,b1=(c(*z)for z in pair)
            if 3 in (pair[0][2],pair[1][2]):pooled.append((mean(a1)*mean(b1))**.5)
            else:local=[min(q,float(i1*j1))for q,i1,j1 in zip(local,a1,b1)]
        new=0
        for g,cnt in Counter(orientations().values()).items():
            T=np.array([permute(g,k)for k in range(8)])
            v=pp(a,b,i,j,l,0)[U,V,X]*pp(d,e,s,j,k,0)[T[Z],T[V],T[W]]
            if max(j,m)<=lim:
                v=np.minimum(v,pp(a,d,j,i,s,g)[V,U,Z]*pp(b,e,m,i,s,g)[Y,U,Z])
            if max(k,l)<=lim:
                v=np.minimum(v,pp(a,e,k,i,s,g)[W,U,Z]*pp(b,d,l,i,s,g)[X,U,Z])
            new+=cnt*min(local[g]**.5,np.sqrt(v).sum())/48
        old=16*t*min(pooled+[np.sqrt(local).mean()])
        cur=16*t*min(pooled+[new])
        assert cur<=old+1e-12
        raw[n]+=old;total[n]+=cur
        cls=tuple(sorted(tuple(sorted((q[0][2],q[1][2])))for q in (x,y)))
        alt[cls]+=old-cur;tests[cls]+=old
    print(cam,tag,raw,total,sum(raw.values()),sum(total.values()))
    print([(k,round(tests[k],4),round(alt[k],4))for k in sorted(tests,key=tests.get,reverse=True)[:12]])
if __name__=='__main__':estimate(*sys.argv[1:])
