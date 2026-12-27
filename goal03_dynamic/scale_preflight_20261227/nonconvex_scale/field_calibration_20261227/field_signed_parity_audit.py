"""Exact signed field/drive parity replay with transformed starts and Brownian innovations.
No stationary arrow data, no parameter selection."""
from field_strang_validation import *
from quartic_camera_stationarity_basis import S
def run():
 rng=np.random.default_rng(202612270794);rows=[];amodes=[tuple(k)for k in S.camera('A')]
 assert all(k[0]%2 for k in amodes)
 for R,r,H in [(3,1.4523611275675177,-2.2997887474),(4,-.07839196865,-4.11981581884),(5,-1.5849875521,-7.7710223513)]:
    C=FieldStrang(R,r,H,.004);D=FieldStrang(R,r,-H,.004);D.model.g=-C.model.g
    sign=np.where(C.model.keys[:,0]%2,1.,-1.);idx=np.array([C.model.idx[k]for k in amodes]);assert np.all(sign[idx]==1)
    X=C.initial(rng,4);Y=X*sign;maxd=0.;maxstep=0.;maxcam=0.
    for _ in range(5):
       f=-C.q*X+C.D(X)+C.active(X);g=-D.q*Y+D.D(Y)+D.active(Y)
       maxd=max(maxd,float(np.max(abs(g-f*sign))))
       z=realnoise(rng,4,C.N);X=C.step_noise(X,z);Y=D.step_noise(Y,z*sign)
       maxstep=max(maxstep,float(np.max(abs(Y-X*sign))));maxcam=max(maxcam,float(np.max(abs(Y[:,idx]-X[:,idx]))))
    assert max(maxd,maxstep,maxcam)<1e-9
    rows.append(dict(R=R,g=C.model.g,H=H,r=r,max_drift_equivariance_error=maxd,max_step_error=maxstep,max_A_readout_error=maxcam,paired_artificial_steps=5))
 out=dict(scope='deterministic signed parity replay of artificial states/innovations only; no stationary arrow measurement',seed=202612270794,A_modes=[list(k)for k in amodes],rows=rows)
 (here/'field_signed_parity_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
