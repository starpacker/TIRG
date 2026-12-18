"""One existing static block, independent transforms and a rational price from all totals."""
from coeff import *
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
import numpy as np
import json,hashlib
from math import isqrt
root=Path(__file__).resolve().parents[1]/'tangent'
def audit():
    frozen=(root/'freeze.md').read_text('utf8')
    for f in ('affine.c','launch.py','warrant.py'):
        digest=hashlib.sha256((root/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()
        assert digest in frozen
    old,new=[(root/(v+'.py')).read_text('utf8') for v in ('warrant','warrant_fix')]
    assert old.replace('9*f*f','18*f*f')==new
    rows=[json.loads(v) for v in (root/'affine.jsonl').read_text('ascii').splitlines()]
    assert len(rows)==512 and all(row['j']==j for j,row in enumerate(rows))
    assert len(set(v['sha'] for v in rows))==512
    assert all(len(bytes.fromhex(v['sha']))==32 for v in rows)
    for j,cap,fee in [(0,F(6),F('8.42e-9')),(1,F('.25'),F('8.85e-12'))]:
        lam=F('.999')/cap
        for row in rows:
            a=row['total'][j]
            assert type(a)==int and -2**63<a<0
            # Rounded raw mean and peak verify the signs, decimal scale and growth.
            m,M=row['mean'][j],row['peak'][j]
            assert 0<m<=M<float(cap)-2e-9
            w=float(lam)*(m+1e-9)
            assert w-1e-13 < -a/2**60 < w/(1-float(lam)*(M+1e-9))+1e-13
        S=sum(v['total'][j] for v in rows)
        q=(F(S,2**44)-F('9.2'))/2**25
        lower=1+q+q*q/2+q**3/6
        price=((1-lower)/lam+fee)/F('.62632568')
        square=F(1+price.numerator*10**15//price.denominator,10**15)
        rms=F(1+isqrt(price.numerator*10**26//price.denominator),10**13)
        assert price<square and price<rms*rms
        print('test total quadratic_upper rms_upper',j,S,float(square),float(rms))
    joint=2/sum(F('9.2')**k/factorial(k) for k in range(80))
    assert joint<F('.00020208')
    print('joint extra risk',float(joint))
    return rows
def replay(row):
    # Only the first existing seed, no new draws or transitions.
    W,D,L,z,q=rec()
    Kvec=np.array([K[j] for j in names])
    unit=np.sqrt(Kvec+1.6)
    D=np.array([float(D[j]) for j in names])
    Q=np.array([float(q[j]) for j in names])
    z=float(z)
    i,j,k=np.array([(a,b,c) for a,b,c in tri if a<=b<=c]).T
    coeff=np.array([float(W[key(names[a],names[b],names[c])])* (6 if a!=b and b!=c else 3 if a!=c else 1)
                    for a,b,c in zip(i,j,k)])
    idx=np.array(waves)%13
    cell=idx@np.array([169,13,1])
    rng=np.random.default_rng(np.random.SeedSequence([59246383175520947455929307918348241,row['j']]))
    out=[]
    for _ in range(256):
        rnd=rng.standard_normal((256,123))
        x=np.empty_like(rnd,dtype=complex)
        x[:,:61]=(rnd[:,:61]+1j*rnd[:,62:])/np.sqrt(2)
        x[:,61]=rnd[:,61]
        x[:,62:]=x[:,60::-1].conj()
        x/=unit
        t=x[:,61].real
        # Direct grid on the full field, recompute rho,c,G,W without C partial sums.
        pad=np.zeros((256,13**3),complex)
        pad[:,cell]=x
        y=np.fft.ifftn(pad.reshape(256,13,13,13),axes=(1,2,3),norm='forward').real.reshape(256,-1)
        p=y-t[:,None]
        r=np.mean(p*p,1)
        c=np.mean(p*p*p,1)/6
        G=t+np.mean(y*y*y,1)/6
        wt=np.exp(.3*np.mean(y*y,1)-np.mean(y*y*y*y,1)/24)
        y3=(x[:,i]*x[:,j]*x[:,k]).real
        U=y3@coeff+t*float(L)
        e=.5*(U*U-z)+(U**4-6*z*U*U+3*z*z)/24+(abs(x)**2-1/Q)@D
        u=y3[:,(i!=61)&(j!=61)&(k!=61)]@coeff[(i!=61)&(j!=61)&(k!=61)]
        pairs=(j==61)&(i!=61)
        ell=(abs(x[:,i[pairs]])**2)@coeff[pairs]+float(L)
        a=1+r/2
        slope=(ell*ell*(.5-z/4)+D[61])/a
        b=(ell*u-c*slope)/a+t*slope
        res=e+slope-G*b
        out.append(np.stack([wt*res**2,wt*b**2],axis=1))
    data=np.vstack(out)
    err=np.max(abs(np.array([data.mean(0),data.max(0)])-np.array([row['mean'],row['peak']])))
    print('one FFT replay, max discrepancy of means/peaks',err)
    assert err<1e-14
    log=np.log1p(-.999/np.array([6.,.25])*(data+1.e-9))
    raw=np.floor((log-1.e-14)*2**44).astype('<i8')
    diff=raw.sum(0)-row['total']
    print('both differences in floor units',*diff)
    assert np.max(abs(diff))<200
if __name__=='__main__':
    assert __debug__
    replay(audit()[0])
