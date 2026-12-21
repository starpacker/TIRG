"""Cross-check unweighted angular moments and directional quadratic responses."""
from shape import *
def check(work,s):
    p=work/(s+'_angular.npz')
    src=np.load(p)
    A,G,L=src['A'],src['G'],src['L']
    h0=src['phi'].max(axis=0)
    ref=json.loads((folder/'signed.json').read_bytes())[s]
    assert ref['stats']==src['stats'].tolist()
    tags=src['tags']
    # Independent identity. Pair kernels use the older G table before integrating over K_J.
    _,items,pairs=shellmaps();r=A.shape[2]
    checks=[]
    for block in (5,6):
        m=branch[block][0]
        w=np.zeros((64,r,r))
        for ip,x in enumerate(items):
            g=G[m-6,ip]
            for e,weight in pairs[ip].items():
                q2=.09*(e-sum(int(u)**2 for u in x))-.412
                w+=weight*(q2*q2*g[:,:r,:r]+q2*(g[:,:r,r:]+g[:,r:,:r])+g[:,r:,r:])
        checks.append(float(np.max(abs(w-A[block,:,:,:,-1]))/np.max(abs(w))))
    checks.append(float(np.max(abs(A[7,:,:,:,-1]-G[2,0,:,:r,:r]))/np.max(abs(A[7,:,:,:,-1]))))
    assert max(checks)<3e-10
    # Powers of actual current labels cannot exceed the global HS rate times unweighted mass.
    d=[]
    for b in range(8):
        R=A[:,:,:,:,-1]*h0[b]
        M=R-A[:,:,:,:,b]
        y=np.linalg.eigvalsh(M)
        d.append(float(y.min()/np.max(abs(R))))
    assert min(d)>-1.e-9
    res=projected(A,tags,L,s)
    for j in (6,7):
        pairs0,link=fold(tags,L[None,...],G)
        true=np.linalg.norm(pairs0[j][2],axis=0)
        assert np.all(true<=res[j-1,7]+1e-10)
        assert np.allclose(np.linalg.norm(link,axis=0),res[7,7],rtol=1e-7,atol=1e-10)
    x=json.loads((folder/'shape.json').read_bytes())
    val=price_levels(res,h0,s)
    np.testing.assert_allclose(val['singlet'],x['terms'][s]['singlet'],rtol=1e-7,atol=1e-11)
    return dict(direction=s,relative=checks,min_eig_relative=d)
if __name__=='__main__':
    w=Path(sys.argv[1])
    tab=[check(w,s)for s in ('a','d')]
    print(tab)
    if '--store'in sys.argv:
        with (folder/'audit.json').open('x',encoding='ascii')as h:json.dump(tab,h,indent=1);h.write('\n')
