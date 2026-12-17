"""Independent scalar, spectral and combinatorial tests of the pupil price.
No paths, proposal draws or use of in-progress formal data."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from itertools import product
from math import exp,log
import sys,os
for k in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import numpy as np
import mpmath as mp
from scipy import special
here=Path(__file__).resolve().parent
pup=here.parent/'pupil'
sys.path.insert(0,str(pup))

def frozen():
    checks=0
    for fname in ('centers.sha256','freeze.sha256'):
        for row in (pup/fname).read_text().splitlines():
            digest,f=row.split()
            path=pup/f
            data=path.read_bytes()
            if path.suffix not in ('.npy','.npz'):
                data=data.replace(b'\r\n',b'\n')
            assert sha256(data).hexdigest()==digest,path
            checks+=1
    print('LF text / raw binary hashes',checks)

def indices():
    # Reconstruct the Wick decay from raw momenta instead of the orbit generator.
    ar=np.load(here.parent/'lens/forms.npz')
    cut,d,orig,lin,shift,Z,LO=[ar[k] for k in ('cut','d','W','linear','shift','Z','LO')]
    pair=ar['pairs']
    words=np.column_stack([pair[:,0]//124,pair[:,0]%124,pair[:,1]//124,pair[:,1]%124])
    wave=np.array([t for t in product(range(-3,4),repeat=3) if sum(k*k for k in t)<=9])
    q=9*(wave**2).sum(1)+2.67010586735269
    arleg=np.r_[np.sqrt(1-.002*q),1]
    decay=np.prod(arleg[words],axis=1)
    lam=decay[cut[:-1]]
    assert np.max(abs(decay-np.repeat(lam,np.diff(cut))))<1e-15
    assert len(wave)==123
    [p]=np.flatnonzero(orig[:,0])
    assert orig[p,0]==1 and d[p]==2
    P=words[cut[p]:cut[p+1],:2]
    assert P.shape==(3,2) and np.array_equal(np.sort(P.ravel()),np.flatnonzero(np.sum(wave**2,axis=1)==1))
    assert np.all(P.sum(1)==122)
    assert np.array_equal(LO,orig[p,:64])
    tmp=orig[:,:64].copy()
    tmp[p]=0.
    assert np.array_equal(tmp,Z)
    z=orig[:,:64]-orig[:,1:]+.94*(lam[:,None]-1)*Z
    z[:,15]-=orig[:,0]
    e=max(np.max(abs(z-lin)),np.max(abs(shift-lam[:,None]*Z)))
    assert e<1e-15
    # Verify no selected orbit uses any discarded raw monomial.
    score=np.linalg.norm(Z,axis=1)*np.sqrt(ar['scale'])
    order=np.argsort(-score*(d==4))
    mask=d<4
    mask[order[:210]]=True
    assert score[order[209]]>score[order[210]]
    assert mask.sum()==276 and not ar['wick'][np.ix_(mask,~mask)].any()
    print('LO shell representatives, retained columns, coefficient error',P[:,1],mask.sum(),e)
    # Forward trial indexing at the unused time t=63.
    sys.path.insert(0,str(here.parent/'weakdual'))
    import lensweak
    _,_,_,C,lin,z,d,_=lensweak.tables()
    assert not C[:,-1].any() and not d[:,-1].any() and z[-1]==lin[-1]==0

def telescope():
    # Exact finite transition matrices with sign conjugacy. Non-normalized w and mixed parity y.
    P=np.array([[6,4,2,3],[4,7,2,2],[2,2,7,4],[3,2,4,6]],object)/F(15)
    G=np.array([[0,1,0,-1],[0,1,-1,0],[0,1,-1,0],[1,0,-1,0]],object)/F(41)
    H=P+G
    assert (P==P.T).all() and (P==P[::-1,::-1]).all()
    assert (H[::-1,::-1]==P-G).all() and (H>0).all() and (H.sum(1)==1).all()
    obs=np.array([F(2),F(-3),F(-3),F(2)])
    y=[obs]+[np.array([F((i+1)**2+j-3,128+i+j) for j in range(4)]) for i in range(1,65)]
    w=[np.full(4,F(1))]+[np.array([1+F((i+j)%5-2,11) for j in range(4)]) for i in range(1,65)]
    rho=[w[0]]
    p=[np.full(4,F(0))]
    for i in range(64):
        rho.append(H.T@rho[-1])
        p.append(H.T@w[i]-w[i+1]+H.T@p[-1])
        assert np.array_equal(p[-1],rho[-1]-w[i+1])
    delta=(rho[64]-rho[48])@obs/4
    direct=rem=F(0)
    for t in range(64):
        r=H@y[t]-y[t+1]-(t==15)*obs
        e,o=(r+r[::-1])/2,(r-r[::-1])/2
        direct+=sum((H-P)@y[t])/4 + (w[63-t]-1)@r/4
        n=63-t
        rem+=((p[n]+p[n][::-1])@e+(p[n]-p[n][::-1])@o)/8
    assert delta==direct+rem and delta!=0
    print('exact 64-step telescope, direct, mixed',float(delta),float(direct),float(rem))

def rank():
    pack=np.load(here/'beta.npz')
    beta,b,k,m,o,D=[pack[key] for key in ('beta','b','k','m','omega','D')]
    assert F(str(D))==F('.9')
    assert (beta[:,63]==0).all() and (b[:,63]==0).all()
    # Compute the un-inverted LMI directly, not the tridiagonal reduction.
    n=63
    N=np.array([[np.cosh(.9/32)-1,np.sinh(.9/32)],[np.sinh(.9/32),np.cosh(.9/32)-1]])
    S=np.eye(n,k=-1)
    for j in range(2):
        B=np.diag(beta[j,:63])-np.outer(b[j,:63],b[j,:63])
        BI=np.linalg.inv(B[::-1,::-1])
        U=np.r_[0.,1/o[1:,j]]
        left=np.diag(np.r_[o[1:]@N[j],0])+BI/m[j]
        assert np.linalg.eigvalsh(B)[0]>0
        def minev(lam):
            L=np.eye(n)-lam*S
            W=1/k[j]+(1-lam*lam)*U
            return np.linalg.eigvalsh((L.T/W)@L-left)[0]
        knots=np.unique(np.r_[np.linspace(-1,1,513),np.linspace(.96,1,401),np.linspace(-1,-.96,401)])
        a=min(map(minev,knots))
        assert a>0
        print('parity, min dense metric eigenvalue, min dense pencil eigenvalue',j,np.linalg.eigvalsh(B)[0],a)

def order():
    import tailprice as tp
    import recheck
    mp.mp.dps=62
    delta=mp.exp(-18)
    worst=0
    for last in (256,512):
        for k in tp.ranks:
            N=last*16384
            p=tp.order(N,k)
            x=mp.mpf(p.numerator)/p.denominator
            val=mp.betainc(N+1-k,k,0,1-x,regularized=True)
            assert val<delta
            worst=max(worst,val/delta)
    assert 4*3*272*8*delta<mp.mpf('.000398')
    assert 6*mp.exp(-10)<mp.mpf('.000273')
    print('largest beta tail fraction of exp(-18)',mp.nstr(worst,14))
    # Direct binomial expansion of g(r)(1-(1-g(r))^64), high precision for cancellation.
    tlist=[F(1,10),F(5,4),F(3),F(7),F(15,2)]
    alist=[F(7,8),F(5,2),F(9,4),F(3),F(7,2)]
    p=F('0.00000222')
    vals=recheck.grid(p,tlist,alist)
    Phi=lambda x:mp.erfc(-x/mp.sqrt(2))/2
    least=mp.inf
    for t,a,y in zip(tlist,alist,vals):
        q=mp.sqrt(2)*mp.erfinv(2*mp.mpf(float(y))-1)
        t=mp.mpf(t.numerator)/t.denominator
        b=(mp.mpf(a.numerator)/a.denominator/t)**2
        total=Phi(q)
        for j in range(1,65):
            c=b*(j+1)
            s=mp.sqrt(1+2*c)
            v=q/s
            total+=(-1)**(j+1)*mp.binomial(64,j)*mp.exp(-c*v*v)/s*(Phi(v+s*t)-Phi(v))
        least=min(least,total*p.denominator/p.numerator)
    assert least>1
    print('minimum exact transfer relative to raw probability',mp.nstr(least,14))

if __name__=='__main__':
    frozen()
    indices()
    telescope()
    rank()
    order()
