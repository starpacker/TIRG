"""Existing authorized *unordered* R3/4/5 independent field/mass static snapshots.
No simulation, no time odd statistic, no R6/confirmation. Exact FFT static means and full spectrum."""
from pathlib import Path
import json,sys,hashlib
import numpy as np
from scipy.fft import irfftn,next_fast_len
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path("tirg_r75_calibrated_static_raw")
seeds={3:[1131,1132],4:[1141,1142],5:[1151,1152]}
params={3:(1.4523611275675177,-2.2997887474011196),4:(-0.0783919686473071,-4.119815818836193),5:(-1.9815948315247183,-7.704731877169397)}
hashes={1131:'a4e2b7d086bbd4aed8ac493e49009e73f7b3defc57c7a83c294b3176b8782bea',1132:'a8fe051b44a4b8766bc6dd4acaa65a8cc78b9275d6064ea99b01076e6da0d617',1141:'57e03820aa18f73e1d827ceda632a1fa8168676b6c362bb2c3270b9bc7eec731',1142:'d1fc5a0aa3b307fc276700dd868aca30d76040d4df2e2fbcdd6284e067b6c38f',1151:'a32bd0fbc72c65573442618740c7a672156bab8da9a5396942156d05c3a5699c',1152:'4137b83b7345a2ccd86f2ffe90710a469b899dad9ad7e8e46dd782244e2f11d5'}
# Fixed physical bands, for all R use the same edges; k=0 excluded. No selecting shells by outcome.
edges=[.25,.4,.55,.7,.85,1.0000001]
def get_stats(y,r,H,R,k2,keys,cubic):
    # y shape [time,chain,nmode] engineering complex, each cos/sin pair as original.
    assert np.allclose(y,np.conj(y[...,::-1]))
    N=y.shape[-1]; i0=N//2; q=y[...,i0].real/np.sqrt(R); V=R**3; tau=r/R**2;F=H/R**2.5;a=.18*np.sqrt(3)
    k2p=k2/R**2
    pow=np.mean(abs(y)**2,axis=(0,1))*R**2  # V E |X_phys,k|², true translation makes mode means zero.
    qmean=float(q.mean());s=float(np.mean((q-qmean)**2));z4=float(np.mean((q-qmean)**4));s3=float(np.mean((q-qmean)**3))
    chi=V*s
    G=float(np.mean(np.sum(abs(y)**2*k2p,axis=-1)/R))
    C3=float(np.mean(cubic))
    source=a*G
    band=[]
    for lo,hi in zip(edges[:-1],edges[1:]):
        ids=(np.sqrt(k2p)>=lo)&(np.sqrt(k2p)<hi)&(k2>0)
        if np.any(ids):band.append(dict(lo=lo,hi=hi,count=int(ids.sum()),mean_k2=float(k2p[ids].mean()),P=float(pow[ids].mean()),dimensionless_9k2P=float(np.mean(9*k2p[ids]*pow[ids]))))
    shells=[]
    for n2 in sorted(set(k2[k2>0])):
        ids=k2==n2
        shells.append(dict(n2=int(n2),count=int(ids.sum()),kappa=float(np.sqrt(n2)/R),P=float(pow[ids].mean())))
    # Fit independent (not used calibration) inverse-shell power using every shell in specified band.
    # Ordinary least squares diagnostic; no inference of uncertainty from modes (correlated).
    fit=[]
    for lo,hi in [(np.sqrt(2)/R,.80),(np.sqrt(2)/R,1.0000001),(.4,.80),(.4,1.0000001)]:
        t=[x for x in shells if x['kappa']>=lo-1e-12 and x['kappa']<=hi]
        if len(t)>=2:
            d=np.array([[1,9*x['kappa']**2] for x in t]);f=np.linalg.lstsq(d,np.array([1/x['P'] for x in t]),rcond=None)[0]
            fit.append(dict(lo=lo,hi=hi,intercept=float(f[0]),slope=float(f[1]),count=len(t)))
    return dict(mean_q=qmean,mean_norm=qmean/np.sqrt(s),G=G,aG=source,C3=C3,source_F=F,stationary_balance=F+source-tau*qmean-C3/18,chi=chi,P1=float(pow[k2==1].mean()),xi_over_L=float(np.sqrt(max(0,chi/float(pow[k2==1].mean())-1))/(2*np.pi)),binder=1-z4/(3*s*s),skew=s3/s**1.5,bands=band,shells=shells,inverse_shell_fit_excluding_first=fit)
rows=[]
for R,ss in seeds.items():
    q=[];filehashes=[]
    for seed in ss:
        p=root/f"R{R}_static_drift_20261227{seed}_snapshots.npz";hv=hashlib.sha256(p.read_bytes()).hexdigest();assert hv==hashes[seed]
        filehashes.append(hv);q.append(np.load(p)['snapshots'])
    x=np.concatenate(q,axis=2) # two independent sets of four chains
    assert x.shape[:3]==(2,150,8)
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=(keys**2).sum(1)
    assert len(keys)==x.shape[-1]
    # Exact Fourier cube average on no-alias grid >=4R+1, spatial expectation normalized.
    P=next_fast_len(4*R+1);pos=keys[:,2]>=0;coords=tuple((keys[pos]%P)[:,i] for i in range(3))
    cub=[]
    for Z in x:
        z=Z.reshape(-1, Z.shape[-1]);out=[]
        for i in range(0,len(z),16):
            v=z[i:i+16];a=np.zeros((len(v),P,P,P//2+1),complex);a[:,coords[0],coords[1],coords[2]]=v[:,pos];f=irfftn(a,s=(P,)*3,axes=(-3,-2,-1))*P**3/np.sqrt(R)
            out.extend(np.mean(f**3,axis=(-3,-2,-1)))
        cub.append(np.array(out).reshape(Z.shape[:2]))
    for j in [0,1]:
        val=get_stats(x[j],*params[R],R,k2,keys,cub[j])
        loo=[get_stats(np.delete(x[j],i,axis=1),*params[R],R,k2,keys,np.delete(cub[j],i,axis=1)) for i in range(8)]
        row={'R':R,'rate':['coarse','fine'][j],'hashes':filehashes,'all':val,
             'single_chain_delete_range':{k:[float(min(u[k] for u in loo)),float(max(u[k] for u in loo))] for k in ['mean_norm','aG','C3','stationary_balance','chi','P1','xi_over_L','binder','skew']},
             'fit_leave_one_intercept_ranges':[[min(z['inverse_shell_fit_excluding_first'][k]['intercept'] for z in loo),max(z['inverse_shell_fit_excluding_first'][k]['intercept'] for z in loo)] for k in range(len(val['inverse_shell_fit_excluding_first']))], 'rootwise':[get_stats(x[j,:,slice(0,4)],*params[R],R,k2,keys,cub[j][:,0:4]),get_stats(x[j,:,slice(4,8)],*params[R],R,k2,keys,cub[j][:,4:8])]}
        rows.append(row)
print(json.dumps({'scope':'separately calibrated existing unordered authorized static diagnostic snapshots R3/4/5, no new data or time odd, finite-burn-step, descriptive delete-one and rootwise only','rows':rows},indent=2))
