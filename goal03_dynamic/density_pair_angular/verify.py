"""Check 10x10 guarded matrices with exact dyadic Sylvester pivots."""
from guard import *
def positive(H):
    assert H.shape==(10,10)and np.array_equal(H,H.T) and np.isfinite(H).all()
    v=[x.as_integer_ratio()for x in H.ravel()]
    d=max(y for x,y in v)
    a=[x*(d//y)for x,y in v]
    p=1
    for k in range(10):
        u=a[k*11]
        assert u>0,(k,u)
        for i in range(k+1,10):
            x=a[10*i+k]
            for j in range(k+1,i+1):
                numerator=u*a[10*i+j]-x*a[10*j+k]
                a[10*i+j],res=divmod(numerator,p)
                assert not res
        p=u
def read(s):return json.loads((root/(s+'.json')).read_bytes())
def audit():
    src=root.parent/'density_bern_two/forms.npz'
    high=root/'high.npz'
    layout=read('layout')
    assert len(layout)==990
    cnt=0
    with np.load(src)as old,np.load(high)as H:
        assert set(old.files)==set(H.files)==set(layout)
        for k,i in layout.items():
            B=H[k];n=int(k.split('_')[2])
            assert i==low[n]and old[k][i:].shape==B.shape
            for M in B:positive(M);cnt+=1
    return dict(count=cnt,src=sha(src),high=sha(high))
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def receipts():
    results=read('audit')
    assert check_counts()==results['count']
    rows=0;checks=0
    for A,entries in family.items():
        for E in entries:
            tag=E+'_'+A
            r=read(tag)
            assert r['D']==read('../density_pair_guard/columns')[tag]['D']
            assert r['raw']==read('../density_time_guard/inputs')['keys'][E]['raw']
            assert r['words']==read('../density_ou_guard/'+E+'_scalar')['meta']['words']
            assert r['rows']==results['count']['words'][E] and r['peak']<1e20
            rows+=r['rows'];checks+=1
            assert set(r['mark'])=={str(v)for k in A for v in (modes[k],122-modes[k])}
            checks+=len(r['mark'])
    return rows,checks
def cache(work):
    for k,h in read('audit')['sha256'].items():
        assert sha(work/k)==h
        tag=k.split('_',1)[1][:-4]
        r=read(tag)
        with np.load(work/k)as z:
            if k.startswith('angles'):
                assert digest(z['G'])==r['G'] and digest(z['L'])==r['L']
            else:
                i=k.split('_')[0][4:]
                assert digest(z['M'])==r['mark'][i]['M']
if __name__=='__main__':
    p=audit();print(p,flush=True)
    path=root/'pivots.json'
    if '--write'in sys.argv:
        with path.open('x')as f:json.dump(p,f,indent=1);f.write('\n')
    assert read('pivots')==p
    if '--pivots-only'not in sys.argv:
        print('matched',receipts(),flush=True)
        if '--work'in sys.argv:cache(Path(sys.argv[1+sys.argv.index('--work')]))
