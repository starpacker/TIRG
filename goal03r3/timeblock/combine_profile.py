"""One initial density and one rejection-information charge, on a common event."""
from window import root,iv,F,rr,R,sys
sys.path.insert(0,str(root))
from marginal import addpath,end
from pathlib import Path
addpath('source_fix')
import rebase
rebase.install()
import numpy as np
def static():
    addpath('visible/profile')
    import sample,range_price
    sample.verify()
    z=range_price.bound()
    with np.load(root/'visible/profile/joint_512.npz') as a,np.load(root/'visible/profile/joint_1024.npz') as b:
        assert all(np.array_equal(a[k],b[k][:512]) for k in a.files)
    stat=rr(min(sample.cost(n) for n in sample.levels))/z
    assert stat>0
    return end(stat+iv.exp(-15))
def credit():
    addpath('weakdual/channel')
    import channel_credit
    assert iv.exp(-10)<R('.0000454')
    return channel_credit.check()
def price(forms,atom,conjugate=True):
    import storage
    assert atom<0
    S=static()
    H=credit()
    tau=F('.014272')
    assert S>0 and H<0
    if conjugate:
        addpath('weakdual/conjugate')
        import support
        assert Path(support.__file__).resolve()==root/'weakdual/conjugate/support.py'
        assert support.tau==tau and iv.exp(-12)<R('.000006145')
        G=support.check()
        P=F('2.3')*(1+tau)
        Q=(1+tau)*4/F('1.7')+F(4,16)
        store=end(storage.storage(forms,rr(P),rr(Q)))
    else:
        G=F(0)
        store=end(storage.storage(forms,Q=rr(4/F('1.7')+F(4,16))))+tau*end(storage.storage(forms))
    before=(1+tau)*S+H+G+store
    after=before+atom
    assert before>after>0
    def kappa(j):
        tv=R('3.26155e-8')
        return end(rr(j)/12+tv*(1+iv.log(2/tv)))
    print('profile S, tau, orientation H, conjugate G, weighted storage, atom, total, kappa',
          *map(float,(S,tau,H,G,store,atom,after,kappa(after))))
    rebase.guard()
    return dict(static=S,channel=H,tau=tau,conjugate=G,storage=store,
            joint_before_atom=before,kappa_before_atom=kappa(before),
            atom_credit=atom,joint=after,kappa=kappa(after))

if __name__=='__main__':
    assert sys.argv[1:]==['--test']
    from window import sample as synthetic
    print('SYNTHETIC weights and rejection')
    price(synthetic(),F('-.002'),False)
