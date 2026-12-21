"""Long-path guards, source sizes, sparse row bounds and conditional map supports."""
from columns import *
from low import pre
from merge import read as read6
from collections import Counter
def evidence(one,five):
    out={}
    for E,src in groups().items():
        tag=code(E)
        root=base/tag
        vals=[(c,m,tuple(r))for c,m,r in json.loads((root/'vals.json').read_bytes())]
        T,nu=assign(E,src,vals,f.Nodes(10))
        assert max(abs(x).max()for x in T.values())<10000 and len(T)<=26
        assert all(min(r for b,r in e)==0 for a,p,e in T)
        assert tuple(map(sum,zip(*E)))!=(0,0,0)
        g=defaultdict(lambda:np.zeros_like(next(iter(T.values()))))
        for (a,p,e),u in T.items():
            if sum(r==0 for b,r in e)!=1:continue
            t=next(j for j,(b,r)in enumerate(e)if r==0)
            assert p<=3 and (len(e)>1 or p<=2)
            assert all(r<=p for _,r in e)
            g[p,e,t]+=abs(u)
        if not g:
            assert tag in ('da','dd')
            continue
        i=next(iter(g))[1][next(iter(g))[2]][0]
        V=list(E);V.remove(i)
        assert len(set(V))==len(V) and not any(tuple(-a for a in v)in V for v in V)
        core=np.vstack(list(g.values()))
        assert len(core)<=60 and len(vals)<11000
        info=json.loads(paths(E)[1].read_bytes())
        assert info['parts']<=30
        visits=0
        for j in range(info['parts']):
            x=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
            word=x['i']>>20
            starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1,len(word)]
            visits=max(visits,int(np.diff(starts).max()))
            assert np.isfinite(x['v']).all()
        assert visits<20000
        # A uniform guard for time regrouping and analytic moment rounding.
        # Reuse the support of common(), allowing all 30 columns and 10 shifted quadrature nodes.
        field=np.array(mass[tag]).T
        h=(np.array([a for a,m,r in vals]))
        top=np.array([core[:,h==s].sum(axis=0).max()for s in range(field.shape[1])])
        coarse=np.zeros(10)
        for m in range(1,10):
            for mask in range(1<<len(V)):
                coef=np.array([reach(V,h,m,mask)for h in range(8)])@field
                coarse[m]+=coef@top*1.e-4
        lookup=np.load(one/(tag+'_compressed.npz'))
        assert int(lookup['events'])<1.e8
        out[tag]=dict(worst=visits,parts=info['parts'],rawrows=sum(info['words']),
                      coarse=coarse.tolist(),rate=core.max().item(),term5=None,term6=int(lookup['events']))
    for s in 'ad':
        i,H,X=pre(s)
        with np.load(five/(s+'5.npz'))as z:
            for tag,t in json.loads(z['meta'].item()).items():
                assert t['emitted']<1.e8
                out[tag]['term5']=t['emitted']
            X=np.concatenate((X,z['T']))
            H+=list(map(tuple,digest(z['ids'],5)))
        n=np.array([len(x)for x in H]);ii=np.load(one/(s+'6ids.npy'),mmap_mode='r')
        M=np.load(one/(s+'6T.npy'),mmap_mode='r')
        assert len(ii)<1800000
        T=np.zeros((7,30))
        for start in range(0,len(X),15000):
            I=slice(start,start+15000)
            for m in range(1,6):
                keep=np.flatnonzero(n[I]==m)+start
                if not len(keep):continue
                names=encode(np.array([H[j]for j in keep],np.uint64))
                count,_,measure=metrics(names,i)
                assert (count==m).all()
                T[m]+=measure@(X[keep]*X[keep])
        for start in range(0,len(ii),32000):
            I=slice(start,start+32000)
            count,_,measure=metrics(ii[I],i)
            assert (count==6).all()
            T[6]+=measure@(M[I]*M[I])
        out[s]['pre']=np.sqrt(T).tolist()
        print(s,np.sqrt(T.max(axis=1)),flush=True)
    return out
if __name__=='__main__':
    q=evidence(*(Path(t)for t in sys.argv[1:3]))
    p=home0/'size.json'
    if '--store'in sys.argv:
        with p.open('x')as h:json.dump(q,h,separators=(',',':'));h.write('\n')
    if p.exists():
        prior=json.loads(p.read_bytes())
        for tag,v in q.items():
            for key,value in v.items():np.testing.assert_allclose(value,prior[tag][key],rtol=1.e-10,atol=1.e-13)
