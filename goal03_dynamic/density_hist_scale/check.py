"""Fixed integer replay including frequency-dependent tail weights."""
from spectral import *
import runpy
spec=runpy.run_path(str(home/'receipt.py'))
profile,output,root,L,X=(spec[k] for k in ('profile','output','root','L','X'))
def verify(w,space,src,n):
    c=param(n)
    E=edges(w)
    entry=setting(w).tolist()
    sys.path.insert(0,str(home.parent/'density_outer'))
    import signed as s
    assert F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])>F(1,8192)
    vec=[np.frombuffer(gzip.decompress((src/(str(n)+j+t+'.gz')).read_bytes()),'<i8').tolist()for j,t in records()]
    assert all(len(v)==len(entry)+7960 and max(map(abs,v))<9*X for v in vec)
    acts=s.exact_mv(space,[v[-7960:-1]for v in vec])
    out={'A':{},'B':{},'k':str(c)}
    for (cam,tag),v,u in zip(records(),vec,acts,strict=True):
        y=v[:-7960];x=v[-7960:-1];t=v[-1]
        tau=F(t,D)
        assert tau>0
        center,_,_,f=target(w,cam,tag)
        clip=tails(w,cam,tag)
        fees=outside(c,clip)
        direct,rhs,width=baseline(c,w)
        assert min(width)>=0 and min(fees.values())>=0
        for i,j,r0 in struct.iter_unpack('<iiq',E):
            wi=y[i]
            rhs[j]+=D*wi*r0
            width[j]+=D*abs(wi)
        defect=root(F(sum((abs(p-v0*(D*D//X))+r)**2 for p,v0,r in zip(rhs,u,width,strict=True)),(P*D**2)**2))
        quad=F(sum(i*j for i,j in zip(x,u,strict=True)),P*X*X)
        inv=(root(quad)+root(8192)*defect)**2
        summed=Counter();cross=0;cost=Counter()
        for (p,z,e),wi,(val,er)in zip(entry,y,f.tolist(),strict=True):
            summed[p]+=wi*wi
            cross+=z*wi+abs(wi)*e
            scale,_=profile(p)
            cost[p]+=(abs(t*val*(L//FG)-wi*scale)+t*er*(L//FG)+abs(wi))**2
        diag=sum(profile(p)[1]*m for p,m in summed.items())/D**2
        direct+=diag+F(2*cross,D*Y)
        known=[F(),F()]
        for p,raw in cost.items():
            q=price(c,144+F(p,500))
            assert q>0
            known[int(p>0)]+=F(raw,(D*L)**2)/q/(4*tau)
        band=(direct+inv)/(4*c*tau)
        outer=tau*sum(fees.values())/4
        result=center+band+sum(known)+outer
        data=dict(tau=str(tau),unscaled_mass_pairs={j:[output(i)for i in arr]for j,arr in clip[1].items()},
            by_rank={j:output(tau*t0/4)for j,t0 in fees.items()},center=output(center),
            direct=output(direct),quad=output(quad),inverse=output(inv),defect=output(defect),
            known=list(map(output,known)),band=output(band),other=output(outer),actual_fourth=output(result))
        out[cam][tag]=data
        print(cam,tag,output(result),flush=True)
    return out
if __name__=='__main__':
    work,band=map(Path,sys.argv[1:3])
    dest=work if '--save'in sys.argv else site
    d=verify(work,band,dest,301)
    path=dest/('refined.json' if '--save'in sys.argv else 'scale.json')
    if path.exists():assert json.loads(path.read_bytes())==json.loads(json.dumps(d))
    elif '--save'in sys.argv:
        with path.open('x')as fp:json.dump(d,fp,indent=1);fp.write('\n')
