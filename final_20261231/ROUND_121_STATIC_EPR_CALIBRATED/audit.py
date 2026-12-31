"""Reanalysis of same 6 authorized unordered calibrated static snapshots R3-5.
Uses static force polynomial (no time trajectory, unpermutation, simulation or R6).
"""
from pathlib import Path
import hashlib,json,sys,math
import numpy as np
from scipy.fft import irfftn,rfftn,next_fast_len
from scipy.signal import lfilter
seeds={3:[1131,1132],4:[1141,1142],5:[1151,1152]}
params={3:(1.4523611275675177,-2.2997887474011196),4:(-0.0783919686473071,-4.119815818836193),5:(-1.9815948315247183,-7.704731877169397)}
hashes={1131:'a4e2b7d086bbd4aed8ac493e49009e73f7b3defc57c7a83c294b3176b8782bea',1132:'a8fe051b44a4b8766bc6dd4acaa65a8cc78b9275d6064ea99b01076e6da0d617',1141:'57e03820aa18f73e1d827ceda632a1fa8168676b6c362bb2c3270b9bc7eec731',1142:'d1fc5a0aa3b307fc276700dd868aca30d76040d4df2e2fbcdd6284e067b6c38f',1151:'a32bd0fbc72c65573442618740c7a672156bab8da9a5396942156d05c3a5699c',1152:'4137b83b7345a2ccd86f2ffe90710a469b899dad9ad7e8e46dd782244e2f11d5'}
m0=9/(2*np.pi*.28)**2
def gaussian_ref(seed,K):
 N=len(K);lam=K+m0;i0=N//2
 rng=np.random.default_rng(seed);rr=rng.standard_normal((6001,4,N))
 z=np.empty(rr.shape,complex);z[:,:,i0]=rr[:,:,i0]
 z[:,:,i0+1:]=(rr[:,:,i0+1:]+1j*rr[:,:,i0-1::-1])/np.sqrt(2)
 z[:,:,:i0]=z[:,:,i0+1:][:,:,::-1].conj()
 a=np.exp(-lam*.002);sigma=np.sqrt(-np.expm1(-2*lam*.002)/lam)
 y=np.empty((3000,4,N),complex)
 for k in range(N):
  init=z[0,:,k]/np.sqrt(lam[k]);innov=sigma[k]*(a[k]*z[1::2,:,k]+z[2::2,:,k])
  y[:,:,k]=lfilter([1],[1,-a[k]**2],innov,axis=0,zi=(a[k]**2*init)[None])[0]
 y=y[1500::10].copy()
 prng=np.random.default_rng(seed+5000000)
 for j in range(4):
  y[:,j]=y[prng.permutation(len(y)),j].copy()
 return y
refgen=gaussian_ref
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path("tirg_r75_calibrated_static_raw")

def calc(z,R,keys,k2,r,H):
    N=len(keys);K=9*k2;zero=N//2;P=next_fast_len(4*R+1);pos=keys[:,2]>=0;neg=np.flatnonzero(~pos);coord=tuple((keys[pos]%P)[:,i] for i in range(3))
    g=.02*np.sqrt(3/R);u=R/3
    x=z.reshape(-1,N);rows=[]
    def field(f):
        a=np.zeros((len(f),P,P,P//2+1),complex);a[:,coord[0],coord[1],coord[2]]=f[:,pos];return irfftn(a,s=(P,)*3,axes=(-3,-2,-1))*P**3
    def project(h):
        a=rfftn(h,axes=(-3,-2,-1))/P**3;out=np.empty((len(h),N),complex);out[:,pos]=a[:,coord[0],coord[1],coord[2]];out[:,neg]=out[:,N-1-neg].conj();return out
    for j in range(0,len(x),16):
        f=x[j:j+16];phi=field(f);A=project(9*sum(field(1j*f*keys[:,k])**2 for k in range(3)));C=project(phi**3)
        def dot(a,b):return (a.conj()*b).real.sum(axis=1)
        B1=-(r+K)*f;B2=-u*C/6;B3=g*A;B4=np.zeros_like(f);B4[:,zero]=H
        scale=g/R**5
        D=1.; b=B1+B2+B3+B4
        z2=dot(f,f)
        # Trace score identity only at actual invariant law, per physical volume.
        fisher=(dot(b,b)-np.sum(K+r)-u*N*z2/2)/R**5
        terms=np.stack([dot(A,B)*scale for B in (B1,B2,B3,B4)],axis=-1)
        eg=dot(f,K*f)
        assert np.max(abs(A[:,zero]-eg))<1e-8
        rows.append(np.column_stack([terms,terms.sum(1),fisher]))
    return np.concatenate(rows).reshape(z.shape[:2]+(6,)).mean(0)

def exact(R,keys,k2,r,H):
    K=9*k2;S=1/(K+m0);N=len(S);d={tuple(k):i for i,k in enumerate(keys)}
    # E||A||^2 via full ordered Wick pairs. A=P 9 |grad phi|².
    EG=(K*S).sum();varA=0.
    for i,p in enumerate(keys):
        for j,q in enumerate(keys):
            if tuple(p+q) in d:varA+=2*(9*np.dot(p,q))**2*S[i]*S[j]
    g=.02*np.sqrt(3/R);scale=g/R**5
    T=np.array([0.,0.,scale*g*(EG**2+varA),scale*H*EG]);
    # Exact Gaussian mean for trace formula with b=(−(K+r)Y−u/6 PY³)+gA+H.
    # E||PY³||² = 9 W² E||Y||² + 6 sum retained ordered triad S_i S_j S_k.
    W=S.sum();triple=0.
    # Count convolution of pair spectra using explicit sums, then retained third via FFT convolution.
    # Use exact finite polynomial convolution via FFT solely as arithmetic, no evolution.
    shape=(next_fast_len(6*R+1),)*3;g0=np.zeros(shape)
    for k,v in zip(keys,S):g0[tuple(k%shape[0])]=v
    conv=np.fft.ifftn(np.fft.fftn(g0)**3).real
    triple=sum(conv[tuple(k%shape[0])] for k in keys)
    u=R/3
    # E v^2+2v cubic via Wick E conjugate modes Y_i [Y³]_i =3 W S_i.
    b2=((K+r)**2*S).sum()+u*W*((K+r)*S).sum()+u*u/36*(9*W**3+6*triple)+g*g*(EG**2+varA)+2*g*H*EG+H**2
    trace=(b2-np.sum(K+r)-u*N*W/2)/R**5
    return np.r_[T,T.sum(),trace]

rows=[]
for R,ss in seeds.items():
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=(keys**2).sum(1);r,H=params[R]
    states=[];refs=[]
    for seed in ss:
        f=root/f'R{R}_static_drift_20261227{seed}_snapshots.npz';assert hashlib.sha256(f.read_bytes()).hexdigest()==hashes[seed]
        states.append(np.load(f)['snapshots']);refs.append(refgen(202612270000+seed,9*k2))
    ref=calc(np.concatenate(refs,axis=1),R,keys,k2,r,H);ea=exact(R,keys,k2,r,H)
    for l,level in enumerate(['coarse','fine']):
        raw=calc(np.concatenate([x[l] for x in states],axis=1),R,keys,k2,r,H);cv=raw-ref+ea
        def summary(x):return {'mean':x.mean(0).tolist(),'roots':[x[:4].mean(0).tolist(),x[4:].mean(0).tolist()],'chains':x.tolist(),'leave_one':[((x.sum(0)-v)/(len(x)-1)).tolist() for v in x]}
        rows.append({'R':R,'level':level,'r':r,'H':H,'expected_ref':ea.tolist(),'raw':summary(raw),'cv':summary(cv)})
print(json.dumps({'scope':'unordered calibrated R3-5 snapshots only, true static polynomial estimators of stationary continuous EPR, finite burn and finite step remain; no observed time-odd records or confirmation','columns':['linear','cubic','activity','field','active_work','trace'],'rows':rows},indent=2))
