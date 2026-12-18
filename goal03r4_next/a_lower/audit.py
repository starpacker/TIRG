"""Virtual order verification from the complete cached retest table, plus a cold subset."""
from angular import *
from math import ceil
def export():
    top,idx,t,s,valid=sources()
    ar=np.load(here/'angular.npz')
    keys=ar['keys']
    values=np.concatenate([np.load(cache/f'{k}.npy') for k in keys])
    assert sha256(values.tobytes()).hexdigest()==str(ar['sha'])
    np.savez_compressed(here/'archive.npz',angular=values)
def audit():
    ar=np.load(here/'angular.npz')
    v=np.load(here/'archive.npz')['angular']
    assert sha256(v.tobytes()).hexdigest()==str(ar['sha'])
    top,where,t,s,valid=sources()
    keys=ar['keys']
    print('archive',v.shape,len(keys),str(ar['sha']))
    assert np.array_equal(keys,np.unique(where[:,:,valid]))
    index=np.argwhere(np.broadcast_to(valid,where.shape))
    keys_all=where[tuple(index.T)]
    order=np.argsort(keys_all,kind='stable')
    index=index[order]
    assert v.shape==(len(index),len(options))
    a=np.broadcast_to(top[:,:,:,None],top.shape+(16,)).copy()
    at=tuple(index.T)
    a[at]=np.minimum(a[at],v)
    columns=[]
    # Independent order statistic by kth partition.
    for k in L.ranks:
        b=np.partition(a,-k,axis=0)[-k]
        b=np.maximum(top[0,:,:,None],b)
        columns.append(b)
    assert np.array_equal(np.stack(columns),ar['levels'])
    print('all rank envelopes reproduced')
    wanted=set(map(int,keys[np.linspace(0,len(keys)-1,16,dtype=int)]))
    init()
    import tiles
    assert np.array_equal(tiles.t,t) and np.array_equal(tiles.scale,s)
    env=tiles.Pupil()
    maximum=0.
    for j,i,x in retest.grouped(wanted):
        key=j*16384+i
        mask=keys_all[order]==key
        pos=index[mask]
        row=v[mask]
        _,g=tiles.draw(np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,key]))),64,True)
        jet=tiles.coeffs(env,np.stack([x]*64),g)
        for r,(rank,col,ti) in enumerate(pos):
            if r>0 and r<len(pos)-1:continue
            radii=np.full(len(options),t[ti])
            trial=tiles.bound(jet,np.array([8*t[ti]/n for _,n in options]),radii)[:,col,:]
            z=np.array([np.partition(trial[:,h],-k)[-k] for h,(k,n) in enumerate(options)])
            base=z*(1+2.e-6)+[.0002,.0002,.002][col]
            maximum=max(maximum,float(np.max(abs(row[r]-base)/np.maximum(base,1e-6))))
            assert np.all(row[r]>=z*(1+1e-6)+[.0001,.0001,.001][col])
    print('cold retest first and last row per index',len(wanted),'max relative gap',maximum)
    sys.path.insert(0,str(r3/'pupil/audit'))
    import endpoint,heat_profile
    endpoint.frozen()
    heat_profile.certify()
    print('source hash and speed check passed')
if __name__=='__main__':
    assert __debug__
    if '--export' in sys.argv:export()
    audit()
