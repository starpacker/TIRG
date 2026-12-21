"""Propose physical-unit dual multipliers; verification in dual.py is independent."""
from fit import *
SCALE=10**24
if __name__=='__main__':
    with TemporaryDirectory() as folder:
        if '--cache' in sys.argv:
            p=Path(sys.argv[sys.argv.index('--cache')+1])
        else:
            p=Path(folder)
            save(p)
        A=sp.load_npz(p/'static.npz')
        R=sp.load_npz(p/'response.npz')
        with np.load(p/'data.npz') as f:y,sc,c0,n8=f['y'],f['sc'],f['c0'],int(f['n8'])
        x=json.loads(gzip.decompress((here/'fit.json.gz').read_bytes()))
        v=np.array(x['5']+x['6'],dtype=float)*1e6/GRID/sc
        u=y+R@v
        u/=np.linalg.norm(u)
        lam=splu((A@A.T).tocsc()).solve(A@(R.T@u))
        log('proposal',u@y+lam@(A@c0),np.linalg.norm(R.T@u-A.T@lam))
        _,upper,_=runlift()
        cols=[t for k in (5,6) for t in upper[k]]
        ids={}
        for t in cols:
            for w in image(*t):
                if len(w)>=4:ids.setdefault(w,len(ids))
        out=dict(static=[(w,round(SCALE*lam[v])) for w,v in ids.items()],dynamic=[])
        for n,vec in [(8,u[:n8]),(7,u[n8:])]:
            rows=defaultdict(dict)
            for w,i,k in build(n,upper,cols,sc,vec):
                rows[w][i]=round(SCALE*k)
            for w,v in rows.items():
                # Remove all gradient contamination with an integer adjustment.
                m=Counter(w)
                j=min(m,key=m.get)
                for i in m:v.setdefault(i,0)
                err=sum(m[i]*v[i] for i in m)
                if err%m[j]:
                    # Bezout fallback
                    from math import gcd
                    g=m[j]
                    coeff={j:1}
                    for i in m:
                        if not err%g:break
                        h=gcd(g,m[i])
                        a=next(x for x in range(10) if (h-x*m[i])%g==0)
                        coeff={k:r*((h-a*m[i])//g) for k,r in coeff.items()}
                        coeff[i]=a
                        g=h
                    for i,z in coeff.items():v[i]-=(err//g)*z
                else:v[j]-=err//m[j]
                assert not sum(m[i]*v[i] for i in m)
                out['dynamic'].append([w,v])
        (here/'multipliers.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
