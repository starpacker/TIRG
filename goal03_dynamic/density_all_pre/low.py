"""Extract the first 848 orbit sums of all collapsed D3 endpoints, by group."""
from close import *
def source(d):
    gs=json.loads((home.parent/'density_adjoint4/g.json').read_bytes())
    assert len(gs)==848
    p=[]
    for a,b,c in gs:
        w=tuple(f.ms[i]for i in bytes.fromhex(a))
        v,n=f.orbit(w,range(48))
        s=sqrt(f.nu(w)/n)
        p.append((len(w),s,b,sum(f.q(i)for i in w)))
        assert abs(s*b-c*prod(1/f.q(i)for i in w))<1e-12
    ranks,W,g,rates=np.array(p).T
    t=json.loads((home/'trial.json').read_bytes())
    for k,x in d.items():
        y=np.array(t['groups'][k]['trial']).sum(axis=0)
        test=np.bincount(ranks.astype(int),weights=x*W*g)
        np.testing.assert_allclose(test,y,rtol=1e-9,atol=1e-10)
    v=sum(d.values())*W
    def groups(y):return np.bincount(ranks[1:].astype(int),weights=y)[1:].tolist()
    out=dict(pre_by_group={k:u.tolist()for k,u in d.items()},
             normalized=v.tolist(),norm2=groups(v[1:]**2),negative2=groups(v[1:]**2/rates[1:]))
    print('L2^2',out['norm2'],'negative^2',out['negative2'])
    return out
if __name__=='__main__':
    x=home/'low.json'
    if '--fast'in sys.argv:
        d={k:np.asarray(v)for k,v in json.loads(x.read_bytes())['pre_by_group'].items()}
    else:
        d={}
        trial_data=run_close([],d)
    y=source(d)
    if '--store'in sys.argv:
        with x.open('x',encoding='ascii')as g:json.dump(y,g,indent=1);g.write('\n')
    else:
        old=json.loads(x.read_bytes())
        np.testing.assert_allclose(old['normalized'],y['normalized'],rtol=4e-8,atol=2e-9)
