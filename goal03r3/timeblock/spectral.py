"""A: nonuniform time weights. Integer verification at all passive eigenvalues."""
from window import root,sys,F,iv,hull,R,rr,sample
from pathlib import Path
from math import ceil
from mpmath.libmp import to_rational
here=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'weakdual/spectrum'))
import check as orig
import same
from check import scale,np,n

def weights(path):
    with np.load(path) as a:
        # All inputs are candidate constants, need not be accurate.
        assert a['k'].shape==(3,2) and a['m'].shape==(2,)
        m=tuple(ceil(float(z)) for z in a['m'])
        k=[[F(ceil(float(z)*1e6),10**6) for z in row] for row in a['k']]
        assert all(z>=0 for row in k for z in row) and min(m)>0
    pre=tuple(sum(v) for v in zip(*k))
    post=tuple(x/8+y for x,y in zip(k[1],k[2]))
    assert min(post)>0 and all(x>=y for x,y in zip(pre,post))
    print('PSD pre, post, backward',*map(str,(*pre,*post,*m)),flush=True)
    return pre,post,m

def verify(name='proposal.npz'):
    path=here/name
    pre,post,m=weights(path)
    B,W=orig.inputs(path)
    for q in range(2):
        a,b,c=orig.witness(B,W,q,F(1),m[q])
        # Remove exactly I, then insert the inverse of the chosen time weights.
        assert n==63
        for i in range(n):
            k=pre[q] if i<48 else post[q]
            a[i,i]+=scale-ceil(scale/k)
        orig.certify(a,b,c,True)
    return pre,post,m

def endpoint(forms,back,weights):
    iv.dps=48
    sys.path.insert(0,str(root/'pupil'))
    from endpoint import sqrtupper
    pre,post,m=weights
    v=forms.charge(same.capped('.9',0,0))
    upper=sum(rr(pre[q])*hull(v,post[q]/pre[q],q) for q in range(2))
    z=F(*to_rational(upper._mpi_[1]))
    y=sum(back[k]*m[q] for q,k in enumerate(('even2','odd2')))
    cross=sqrtupper(z*y)
    trial=(-back['signed']-cross-F('.106401'))/10**6
    assert trial>0
    print('weighted A cross, signed lower',float(cross),float(trial))
    d=dict(back)
    d.update(cross=cross,weighted_mean=trial,equal_mean=back['mean'],mean=max(trial,back['mean']))
    return d

if __name__=='__main__':
    assert __debug__ and sys.argv[1:]==['--test']
    print('SYNTHETIC energy and backward inputs')
    endpoint(sample(),dict(even2=F('5.33'),odd2=F('.94'),signed=F('-9.2'),mean=F('6e-6')),verify())
