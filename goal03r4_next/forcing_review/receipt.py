"""Independent integer ledger, one archived static block via a full real grid and ordered force."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import json,os,sys,hashlib
for flag in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[flag]='1'
import numpy as np
base=Path(__file__).resolve().parents[1]
source=base/'forcing'
sys.path.insert(0,str(base/'affine_review'))
from coeff import rec,waves,names,tri,key,K

caps=tuple(map(F,('8','6','45','36','30','700','500','400','350','.010','.000056')))
fees=tuple(map(F,('1.08e-7','1.02e-7','2.22e-6','1.67e-6','1.11e-6','8.67e-6','8.71e-6','7.09e-6','4.87e-6','0','0')))
lambdas=tuple(min(F('.99')/cap,F(u)) for cap,u in zip(caps,('.002','.045','.002','.04','.24','.002','.035','.18','1','24','1e6')))
guards=np.array([1e-7]*5+[1e-6]*4+[1e-11,1e-14])
cols='e2 o2 e4 e2o2 o4 e6 e4o2 e2o4 o6 q s'.split()
def audit():
    txt=(source/'freeze.md').read_text('utf8')
    for name in ('engine.c','launch.py','cover.py'):
        raw=(source/name).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(raw).hexdigest().upper() in txt
    rows=[json.loads(x) for x in (source/'moments.jsonl').read_text('ascii').splitlines()]
    assert len(rows)==256 and all(u['j']==i for i,u in enumerate(rows))
    assert len(set(x['sha'] for x in rows))==256 and all(len(bytes.fromhex(x['sha']))==32 for x in rows)
    print('column lambda exact_sum mean peak upper_pi')
    for j,(cap,lam,fee) in enumerate(zip(caps,lambdas,fees)):
        for v in rows:
            val=v['total'][j]
            assert type(val)==int and -2**63<val<0
            a,h=v['mean'][j],v['peak'][j]
            assert 0<a<=h and h+guards[j]<float(cap)
            y=float(lam)*(a+guards[j]);z=float(lam)*(h+guards[j])
            assert y-1.e-11 < -val/2**60 < y/(1-z)+1.e-11
        agg=sum(u['total'][j] for u in rows)
        q=(F(agg,2**44)-10)/2**24
        lo=sum(q**i/factorial(i) for i in range(11+1))
        price=((1-lo)/lam+fee)/F('.62632568')
        upper=1+price.numerator*10**16//price.denominator
        print(cols[j],lam,agg,'%.10g'%(sum(u['mean'][j] for u in rows)/256),
              '%.10g'%max(u['peak'][j] for u in rows),str(upper//10**16)+'.'+str(upper%10**16).zfill(16))
    risk=11/sum(F(10)**j/factorial(j) for j in range(90))+F('1e-30')
    assert risk<F('.0004994')
    print('joint extra risk less than .0004994',float(risk))
    return rows[0]
def replay(row):
    W,D,L,z,q=rec()
    z=float(z)
    q=np.array([float(q[j]) for j in names])
    D=np.array([float(D[j]) for j in names])
    freqs=np.array([K[v] for v in names])
    unit=np.sqrt(freqs+1.6)
    cells=(np.array(waves)%13)@np.array([169,13,1])
    # Build all ordered pairs including zero. Put each product in its sum wave vector.
    i,j,k=np.array(sorted(tri,key=lambda x:-x[2])).T
    offset=np.r_[0,np.bincount(122-k).cumsum()[:-1]]
    cv=np.array([float(W[key(names[a],names[b],names[c])]) for a,b,c in zip(i,j,k)])
    pair=.01*(freqs[i]+freqs[j]-freqs[k])
    nr=128
    seed=31291354097296207454061589705011072
    rng=np.random.default_rng(np.random.SeedSequence([seed,row['j']]))
    ans=[]
    for _ in range(65536//nr):
        g=rng.standard_normal((nr,123))
        x=np.empty_like(g,dtype=complex)
        x[:,:61]=(g[:,:61]+1j*g[:,62:])/np.sqrt(2)
        x[:,61]=g[:,61]
        x[:,62:]=x[:,60::-1].conj()
        x/=unit
        pad=np.zeros((nr,13**3),complex);pad[:,cells]=x
        grid=np.fft.ifftn(pad.reshape(nr,13,13,13),axes=(1,2,3),norm='forward').real.reshape(nr,-1)
        weight=np.exp(.3*np.mean(grid*grid,axis=1)-np.mean((grid*grid)**2,axis=1)/24)
        prod=x[:,i]*x[:,j]
        force=np.add.reduceat(prod*pair,offset,axis=1)
        theta=force*(np.sqrt(.0005)*np.minimum(1,np.sqrt(34.375/np.sum(abs(force)**2,axis=1))))[:,None]
        Q=sum(np.sum(abs(theta[:,freqs==k0])**2,axis=1)/d for k0,d in [(9,3),(18,6),(45,12)])
        u=(prod*x[:,k]).real@cv+float(L)*x[:,61].real
        e=1+.5*(u*u-z)+(u**4-6*z*u*u+3*z*z)/24+(abs(x)**2-1/q)@D
        o=u*(1-z/2)+u**3/6
        ans.append(np.stack([e**2,o**2,e**4,(e*o)**2,o**4,e**6,e**4*o**2,e**2*o**4,o**6,Q,(Q-.0001)**2],1)*weight[:,None])
    y=np.vstack(ans)
    delta=np.max(abs(np.array([y.mean(0),y.max(0)])-np.array([row['mean'],row['peak']])),axis=0)
    assert np.max(delta/guards)<1e-5
    print('mean/peak discrepancy as fraction of guard',*['%.4g'%v for v in delta/guards])
    cap=np.array(caps,float)
    log=np.log1p(-np.array(lambdas,float)*np.minimum(y+guards,cap))
    v=np.floor((log-1e-13)*2**44).astype('<i8')
    err=v.sum(0)-row['total']
    print('integer differences in 2^-44 units',*err)
    assert max(abs(err))<5000
if __name__=='__main__':
    assert __debug__
    replay(audit())
