"""Stationarity-null projector for Gaussian conditional polynomial.
Exact physical shift null; Gaussian gap and diagnostic implementation.
"""
from stationary_chaos_filter import *
from continuous_poly_signal import e_expect

class CondSubset:
    def __init__(self,cam,ixs):
        self.B=cam.shape[1];self.ixs=np.array(ixs)
        self.frames=Tf[self.ixs];self.camera=cam
        self.R=RC[:,self.ixs[:,None],self.ixs[None,:]]
        self.Rinv=np.linalg.inv(self.R)
        self.beta=np.linalg.solve(self.R,cam.transpose(2,0,1))
    def crossframe(self,t):
        d=t-self.frames;u=np.exp(-q[obs,None]*abs(d)[None])/q[obs,None]
        return u,-q[obs,None]*np.sign(d)[None]*u
    def m(self,t):
        u,du=self.crossframe(t);M=np.zeros((self.B,N),complex);dM=M.copy()
        M[:,obs]=np.einsum('ki,kib->bk',u,self.beta);dM[:,obs]=np.einsum('ki,kib->bk',du,self.beta)
        return M,dM
    def cv(self,t,s):
        d=t-s;a=np.exp(-q*abs(d))/q;da=-q*np.sign(d)*a
        u,du=self.crossframe(t);f,_=self.crossframe(s)
        rhs=np.einsum('kij,kj->ki',self.Rinv,f)
        a[obs]-=np.sum(u*rhs,axis=1);da[obs]-=np.sum(du*rhs,axis=1)
        return a,da
    def local(self,t):return self.cv(t,t)

def poly_given(C,J=3):
    r,d=odd_full(C,J)
    m0,_=C.m(0.);mt,_=C.m(.016);v0,_=C.local(0.);vt,_=C.local(.016)
    ae=.5*np.sum(hcoef[None]*(abs(m0)**2-abs(mt)**2+v0[None]-vt[None]),axis=1)
    h=.0001
    aeE=ae*e_expect(C,0,J=3)+(e_expect(C,h,J=3)-e_expect(C,-h,J=3))/(2*h)
    return ae+aeE+r.sum(1)+d.sum(1)

def expected_rank2(C,basis,coef):
    out=np.zeros(C.B)
    for (k,F),c in zip(basis,coef):
        idx=np.where(obs==k)[0][0];R=RC[idx];u=R[:,C.ixs]
        M=u@C.beta[idx]
        V=R-u@C.Rinv[idx]@u.T
        out+=c*((M.conj()*(F@M)).sum(axis=0).real+np.trace(F@V))
    return out

def defect(cam,basis,coef):
    C0=CondSubset(cam,[0,1,2,3]);C1=CondSubset(cam,[1,2,3,4])
    a0=poly_given(C0)-expected_rank2(C0,basis,coef)
    a1=poly_given(C1)-expected_rank2(C1,basis,coef)
    return a0-a1

def gap():
    s=[]
    for k in obs[obs>61]:
        j=np.where(obs==k)[0][0];R=RC[j];r=R[:4,:4];cross=R[:4,1:]
        d,U=np.linalg.eigh(r);W=U@np.diag(d**-.5)@U.T
        T1=W@cross@W
        ss=float(np.linalg.svd(np.linalg.matrix_power(T1,4),compute_uv=False)[0])
        s.append(ss)
    s0=max(s)
    return dict(mode_singulars_T4=s,degree1_gap=(1-s0)/8,degree4_gap=(1-s0**4)/8)

def run():
    ba,wh=bases();old=json.load(open(here/'stationary_chaos_filter.json'));coef=np.array(old['coefficients'])[:,-1]
    rows=[];start=time.time()
    for seed in (202612270522,202612270523):
        cam=camera(seed);V=np.load(here/f'cont_signal_{seed}.npz')['values'][:,-1]
        X=feature(cam,wh);lead=V-X@coef;vals=[]
        for k in range(0,len(lead),8):
            A=cam[:,k:k+8,:]
            p=defect(A[:4],ba,coef);s=defect(A[1:],ba,coef)
            vals.append(np.column_stack([p,s]))
            print(seed,k+8,time.time()-start,flush=True)
        D=np.concatenate(vals);adj=D[:,0]-D[:,1];corr=lead-.25*adj
        v=np.mean(D**2);w=np.mean(adj**2)
        obs=dict(seed=seed,filtered_norm2=float(np.mean(lead**2)),shift_defect_norm2=float(v),defect_SE=float(np.std(np.mean(D**2,axis=1),ddof=1)/np.sqrt(len(D))),adjoint_norm2=float(w),inner_product=float(np.mean(lead*adj)),post_quarter_step_norm2=float(np.mean(corr**2)),post_quarter_step_SE=float(np.std(corr**2,ddof=1)/np.sqrt(len(corr))),exact_identity_sample_ratio=float(np.mean(lead*adj)/v))
        print(json.dumps(obs),flush=True);rows.append(obs);np.savez_compressed(here/f'shift_projection_{seed}.npz',lead=lead,defect=D,adj=adj,corrected=corr)
    ret=dict(scope='exact physical stationarity null; Gaussian shift operator gap ordinary floating screen; second-order ν3 projection diagnostics, no actual KL',gap=gap(),rows=rows,elapsed=time.time()-start)
    print(json.dumps(ret),flush=True);(here/'stationary_shift_projector.json').write_text(json.dumps(ret,indent=2)+'\n')
if __name__=='__main__':run()
