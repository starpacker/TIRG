"""Reproduce the 4,096-field design screen only. No trajectories or gates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'prefix_credit'))
from current import st,np,prepare,fourier,direct,K,ether
from scipy.special import logsumexp

def screen():
    rng=np.random.default_rng(3921412586)
    finish,fn,_=prepare()
    try:
        x=fourier(rng.standard_normal((4096,123)))/np.sqrt(K+1.6)
        w=np.exp(.3*st.norm(x)-np.mean(st.space(x)**4,axis=1)/24)
        y=fn(x)
        assert np.max(abs(direct(x[:64])-y[:64]))<1e-10
        r,d,t=y.transpose(1,0,2)
        e=(d+t)/2
        o=(d-t)/2
        q=K.copy()
        q[62:]=K[:61]  # real and imaginary coordinates use the same ordering.
        s=np.where(K==45,1.,-1.)
        yr=fn(x*s)
        t0=np.where(q==45,1.,-1.)
        assert np.max(abs(yr[:,1]*t0-t))<1e-10
        assert np.max(abs(yr[:,0]*t0+r))<1e-10
        assert not np.any(r[:,q==45])
        cols=(e,o,d,r)
        def row(mask):
            return 16*.001/4*np.average([np.sum(v[:,mask]**2,axis=1) for v in cols],weights=w,axis=1)
        print('K, T-even mismatch, T-odd mismatch, total, reference actuation')
        for n in sorted(set(q)):print(int(n),*row(q==n))
        print('all',*row(q>=0))
        print('camera shells',*row(np.isin(q,[9,18,45])))
        print('off-camera nonzero',*row(~np.isin(q,[0,9,18,45])))
        trial=ether.trials(x)[0].mean(1)
        mask=~np.isin(q,[0,9,18,45])
        b=e[:,mask]
        joint=np.sum(b*b,axis=1)
        cross=2*np.sum(b*(o+r)[:,mask],axis=1)
        print('unmasked no-gate kernel surrogate energy and cross under trial',
            np.average([trial*joint,trial*cross],axis=1,weights=w)*.004)
        print('q=.001 nominal design contrast for uncapping',
            np.average(np.maximum(0,.0005*np.sum(o*o,axis=1)-.001),weights=w)*8)
        print('s-loss from c²/.003, excess a',np.average(np.array([
            (.0005*np.sum(r*d,axis=1))**2/.003,4*np.maximum(0,.00025*np.sum(r*r,axis=1)-.003)]),
            axis=1,weights=w)*16)
    finally:finish()

def algebra():
    # Check the T quotient formula without instantiating a physical proposal.
    u=np.array([-1,1])
    cases=0
    err=0.
    for L in (-8.,-.1,0.,.25,7.):
        for base in (-4,-.2):
            for inc in (-.5,.6):
                for hop in (0.,.02,.3):
                    old=base+u*L
                    new=base+inc+u*(L+hop)
                    g=logsumexp(new)-logsumexp(old)
                    alt=inc+np.log(np.cosh(L+hop)/np.cosh(L))
                    err=max(abs(g-alt),err)
                    assert g>=inc+hop*np.tanh(L)-1e-14
                    cases+=1
    print('orbit comparisons, discrepancy',cases,err)
    assert err<1e-14
if __name__=='__main__':
    algebra()
    screen()
