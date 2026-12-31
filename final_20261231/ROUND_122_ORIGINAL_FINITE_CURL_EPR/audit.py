"""Static curl-moment bound diagnostic on already acquired original F=0 records.
No physics integration, time-odd movie, R6 or confirmation. Source exact OU reference only.
"""
import json,numpy as np,hashlib
from pathlib import Path
from scipy.optimize import brentq
from scipy.signal import lfilter
A=.18*np.sqrt(3);M=6.
rows=[]
paths={4:'first_gate_R4_static_preflight_raw_20261230',5:'first_gate_R5_matched_raw_20261230'}
def geom(keys,R):
    K=np.sum(keys**2,axis=1);lookup={tuple(x):i for i,x in enumerate(keys)};N=len(K)
    # exact nonnegative integer numerator per k, normalize after summing.
    numer=[]
    for k in keys:
        numer.append(sum((int(K[i])-int(K[lookup[tuple(p-k)]]))**2 for i,p in enumerate(keys) if tuple(p-k) in lookup))
    numer=np.array(numer,dtype=np.int64);W=numer/(N*R**4)
    assert np.all(W>=0) and np.all(W==W[::-1]) and W[N//2]==0
    return W,numer

def val(pow,Q,z,ks,beta,W,R):
    N=len(W);U=float(np.dot(pow,W));U2=float(np.dot(pow,W**2));den=1+M*np.sqrt((9*ks.mean()+z/6-beta)/(N/R**3));load=U-np.sqrt(Q*U2)/(4*M)
    return dict(U=U,U2=U2,Q=float(Q),z=float(z),load=float(load),lower_sigma=float((A*max(0,load)/den)**2),den=float(den))
for R,path in paths.items():
    p=Path(path);rec=json.loads((p/'RECEIPT.json').read_text());d=np.load(p/'STATIC_DEVELOPMENT.npz');keys=d['keys'];K=d['K'];N=len(K);ks=K/(9*R**2);W,num=geom(keys,R)
    assert rec['scalar_columns'][4]=='D4' and rec['scalar_columns'][8]=='Z'
    seed=rec['seed'];H=rec['step_coarse'];first=rec['first_coarse_retained_step'];count=int(d['stat_count']);zero=N//2
    rr=np.random.default_rng(seed).standard_normal((8001,4,N));noise=np.empty(rr.shape,complex)
    noise[:,:,zero]=rr[:,:,zero];noise[:,:,zero+1:]=(rr[:,:,zero+1:]+1j*rr[:,:,:zero][:,:,::-1])/np.sqrt(2);noise[:,:,:zero]=noise[:,:,zero+1:][:,:,::-1].conj()
    for j,tau in enumerate(d['taus']):
        r=R**2*tau;u=R/3;g=.02*(R/3)**-.5
        def b_at(m):
            v=np.sum(1/(m+K));src=g*np.sum(K/(m+K));return brentq(lambda b:r*b+u*(b**3+3*b*v)/6-src,0.,40.)
        m=brentq(lambda m:m-r-u*(b_at(m)**2+np.sum(1/(m+K)))/2,.001,100.);lam=m+K;a=np.exp(-lam*H/2);c=np.sqrt(-np.expm1(-lam*H)/lam)
        Y=np.empty((4000,4,N),complex)
        for k in range(N):
            init=noise[0,:,k]/np.sqrt(lam[k]);innov=c[k]*(a[k]*noise[1::2,:,k]+noise[2::2,:,k]);Y[:,:,k]=lfilter([1.],[1.,-a[k]**2],innov,axis=0,zi=(a[k]**2*init)[None,:])[0]
        Y=Y[first-1:];assert len(Y)==count
        # U zero-mode weight exactly zero; reference can stay centered.
        Y2=(abs(Y)**2).mean(0)/R;exact=1/(R*lam)
        # reference z uses anchor; Q is raw in both arms.
        qref=(Y[:,:,zero].real+b_at(m))/np.sqrt(R)
        zref=(abs(Y[:,:,K>0])**2).sum(-1)/R+qref*qref
        Ezref=(1/lam).sum()/R+b_at(m)**2/R
        for l,lev in enumerate(['coarse','fine']):
            s=d['full_square_sum'][l,j]/(R*count);arr=d['physical_scalar'][:,l,j];q,fluct,grad,c3,d4,*_=np.moveaxis(arr,-1,0);Qraw=q**4+6*q*q*fluct+4*q*c3+d4;assert np.min(Qraw-arr[:,:,8]**2)>=-1e-8;Q=Qraw.mean(0);z=arr[:,:,8].mean(0);cv=s-Y2+exact;cz=z-zref.mean(0)+Ezref
            assert np.max(abs(z-s.sum(1)))<1e-10,(R,tau,lev,z,s.sum(1))
            def report(p,z):
                pooled=val(p.mean(0),Q.mean(),z.mean(),ks,-tau,W,R);loo=[]
                for i in range(4):
                    sub=np.arange(4)!=i;loo.append(val(p[sub].mean(0),Q[sub].mean(),z[sub].mean(),ks,-tau,W,R))
                return {'pooled':pooled,'leave_one':loo}
            rows.append({'R':R,'tau':float(tau),'level':lev,'raw':report(s,z),'cv':report(cv,cz),'sha256':hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),'N':N,'Wmax':float(W.max()),'Wnum':num.tolist()})
print(json.dumps({'scope':'original zero-field static archived finite-burn moments; exact finite Fourier angular weights, no full high snapshot, no physics or time odd; conditional stationary formula, empirical means not certified','rows':rows},indent=2))
