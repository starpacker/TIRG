"""Exact ordered HS block formula for momentum-dependent prices."""
from pathlib import Path
import sys
site0=Path(__file__).resolve().parent
sys.path.insert(0,str(site0.parent/'density_lag_three_high'))
from shift import *
from collections import Counter
rad=16384
weights=np.array([1024,32,1],np.int32)
mom=f.ix.astype(np.int32)@weights
channels=[(1,0),(1,1),(1,2),(1,3),(2,0),(2,1),(2,2),(3,0),(3,1)]
def code_w(x):return [int(j)for j in x]
def ordered():
    # Order indices on both sides, hence no multinomial coefficients in this table.
    iv0=iv
    Q=1/iv0
    out=np.zeros((9,2*rad+1))
    grid=np.full(2*rad+1,-1,np.int32)
    grid[rad+mom]=np.arange(123)
    empty=idx[(0,0,0)]
    out[0,rad]=f.bias**2*Q[empty]
    out[1,rad+mom]=f.lin**2
    j,k=np.indices((123,123))
    j=j.ravel();k=k.ravel()
    p=mom[j]+mom[k]
    x=grid[p+rad];s=x>=0
    dot=f.ix@f.ix.T
    v=-.412-.18*dot
    w=-.412+.18*dot
    def bin2(h):return np.bincount(rad+p,weights=h,minlength=2*rad+1)
    out[2]=bin2(s*Q[x]*v[j,k]**2*iv0[j]*iv0[k])
    out[4,rad]=123*f.lin**2
    out[5]=bin2(s*(Q[j]*w[k,x]+Q[k]*w[j,x])**2*iv0[x]*iv0[j]*iv0[k])
    out[6]=bin2((Q[j]+Q[k])**2*iv0[j]*iv0[k]/16)*bin2(iv0[j]*iv0[k])
    # Last 3-to-0 annihilation: x is currently the *negative* of the closing leg.
    y=np.where(s,122-x,0)
    out[7,rad]=(s*(Q[j]*v[k,y]+Q[k]*v[j,y]+Q[x]*v[j,k])**2*iv0[x]*iv0[j]*iv0[k]/9).sum()
    for i in range(123):
        z0=grid[mom[i]+p+rad]
        a=z0>=0
        Z=z0[a];J=j[a];K0=k[a]
        var=iv0[i]*iv0[J]*iv0[K0]
        out[3]+=np.bincount(mom[Z]+rad,weights=Q[Z]*var/36,minlength=2*rad+1)
        out[8]+=np.bincount(mom[Z]+rad,weights=(Q[i]+Q[J]+Q[K0])**2*iv0[Z]*var/36,minlength=2*rad+1)
    np.testing.assert_allclose(out,out[:,::-1],rtol=4e-12,atol=1e-13)
    old=np.asarray(json.loads((local/'middle5.json').read_bytes())['op'])
    expected=np.zeros_like(old)
    for g,(a,b)in enumerate(channels):
        for n in range(a,8):
            m=n-a+b
            if m:expected[m,n]+=sqrt(out[g].max()*factorial(n)*factorial(m))/factorial(n-a)
    np.testing.assert_allclose(expected[4:],old[4:],rtol=3e-11)
    return out
if __name__=='__main__':
    print(ordered().max(axis=1))
