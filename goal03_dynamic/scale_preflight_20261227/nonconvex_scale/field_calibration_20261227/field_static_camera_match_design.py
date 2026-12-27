"""Frozen-camera static/time-symmetric matching diagnostics; no arrow data.
Only after static candidates qualify. Does not change detector or movie protocol."""
from field_strang_validation import *
from quartic_camera_stationarity_basis import S
SHELLS=[9,18,45];FRAME=.004
def metrics(A,dt,noise):
 # all fields have zero mean by translation on nonzero modes; estimate centered sample covariance.
 rows=[]
 for j,k in enumerate(SHELLS):
    x=A[j];mu=x.mean(axis=(0,1));Y=x-mu;v=float(np.mean(abs(Y)**2));acf=[]
    for d in range(min(len(Y)//4,round(.6/dt))+1):
       acf.append(float(np.mean((Y[d:]*Y[:len(Y)-d].conj()).real)/v))
    cross=np.flatnonzero(np.array(acf)<np.exp(-1));tau=None
    if len(cross):
       i=int(cross[0]);tau=dt*(i-1+(acf[i-1]-np.exp(-1))/(acf[i-1]-acf[i]))
    rows.append(dict(shell=k,S=v,SNR=v/noise[k],tau_symmetric=tau,frame_over_tau=FRAME/tau if tau else None))
 return rows
def run(R,r,H,seed,n=16,h=.002,burn=8.,sample=16.):
 C=FieldStrang(R,r,H,h);rng=np.random.default_rng(seed);X=C.initial(rng,n);idx=[np.flatnonzero(C.model.K==k) for k in SHELLS];noise={int((k-1487)/500):float(v)for k,v in S.noise().items()}
 assert set(noise)==set(SHELLS)
 cams={name:[tuple(k)for k in S.camera(name)]for name in ['A','B']}
 assert all(sorted([int(9*np.dot(k,k))for k in cams[name]])==sorted(SHELLS*2)for name in cams)
 st=time.time();B=round(burn/h);T=B+round(sample/h);stride=max(1,round(.004/h));out=[[]for _ in SHELLS]
 for j in range(T):
    X=C.prop(X,rng)
    if j>=B and (j-B)%stride==0:
       for i,ix in enumerate(idx):out[i].append(X[:,ix].copy())
    if j%1000==999:print('static camera',R,j+1,T,time.time()-st,flush=True)
 A=[np.array(a)for a in out];res=metrics(A,h*stride,noise);jk=[]
 for j in range(n):
    z=metrics([np.delete(x,j,axis=1)for x in A],h*stride,noise);jk.append([[r['S'],r['SNR'],r['tau_symmetric'] if r['tau_symmetric'] is not None else np.nan,r['frame_over_tau'] if r['frame_over_tau'] is not None else np.nan]for r in z])
 jk=np.array(jk);se=np.sqrt((n-1)/n*np.sum((jk-jk.mean(0))**2,axis=0))
 out=dict(scope='static moments and time-symmetric shell autocovariance only, exact original detector variance and .004 frame gap, finite-burn fixed-step diagnostic',R=R,r=r,H=H,seed=seed,n=n,h=h,burn=burn,sample=sample,noise=noise,cameras={k:[list(x)for x in v]for k,v in cams.items()},rows=res,jackknife_SE_S_SNR_tau_frame_ratio=se.tolist(),elapsed=time.time()-st)
 (here/f'R{R}_static_camera_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'R{R}_static_camera_{seed}.npz',**{f'shell{k}':v for k,v in zip(SHELLS,A)});print(out,flush=True)
def design_audit():
 cams={name:[tuple(k)for k in S.camera(name)]for name in ['A','B']};noise={int((k-1487)/500):float(v)for k,v in S.noise().items()};rows=[]
 for name,cam in cams.items():rows.append(dict(camera=name,modes=[list(k)for k in cam],shells=sorted([int(9*np.dot(k,k))for k in cam]),all_noise=[noise[int(9*np.dot(k,k))]for k in cam]))
 assert rows[0]['shells']==rows[1]['shells']==sorted(SHELLS*2)
 out=dict(scope='exact frozen camera shell/noise code audit, no trajectory or parameter change',rows=rows,frame=FRAME)
 (here/'field_static_camera_design_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':design_audit()
