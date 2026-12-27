"""Same original fixed physical passive cameras, weak score null diagnostic.
Finite-step passive trajectories from Gibbs, trial static scores. No KL estimate."""
from centered_weak_score_gauge import *
from strang_passive_kernel import StrangChain
from frozen_movie_control import FrozenMovie
from pathlib import Path
def sd(x):return float(np.std(x,ddof=1))
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
def cheap(X):
    F,KF=M.field(np.stack([X,K*X]));b=M.modes(F*KF)-.5*K*M.modes(F*F);B=-(1+K)*X-M.modes(F**3)/6
    DB=-.5*M.modes(F*F);DB[:,i0]-=1
    LB=-N*X[:,i0].real+dot(DB,B)
    return b,dot(b,B),B[:,i0].real,LB
def endpoint(X,coeffs):
    b,B,odd,even=features(X);h,dh,Lh=apply(odd,c1);ell,de,Le=apply(even,c2);Ec=[apply(even,x)[0]for x in coeffs]
    return h,dh[:,i0].real,ell,np.array(Ec).T
def run(seed=202612270612,n=1536,h=.001):
    t=time.time();rng=np.random.default_rng(seed)
    C=StrangChain(3,1.,h);F=StrangChain(3,1.,h/2);W=FrozenMovie(C,.004)
    cs_info=json.loads((here/'centered_weak_score_gauge.json').read_text())['rows'];cs=np.array([x['c']for x in cs_info]);coefs=[np.array(x['ell_coeff'])for x in cs_info]
    X,p=sample(rng,n);OUT=[];coarse=int(round(.016/h));sub=int(round(.004/h));assert coarse==4*sub
    for X0 in np.array_split(X,n//64):
        a0=endpoint(X0,coefs);N0=cheap(X0);Y=[X0.copy(),X0.copy()];p0=[N0,N0];mom=[np.zeros((len(X0),3)),np.zeros((len(X0),3))];movies=[[X0.copy()],[X0.copy()]]
        def step(A,Y,noise,j):
            old=Y;Y=A.solve(A.mean_passive(Y)+A.c*noise,tol=1e-12);now=cheap(Y);b,d,b0,lb=p0[j];bn,dn,b0n,lbn=now
            mom[j][:,0]+=dot((b+bn)/2,Y-old);mom[j][:,1]+=(d+dn)*A.h/2;mom[j][:,2]+=(lb+lbn)*A.h/2;p0[j]=now
            return Y
        for k in range(coarse):
            z1=realnoise(rng,len(X0),N);z2=realnoise(rng,len(X0),N);z=(F.a*F.c*z1+F.c*z2)/C.c
            Y[0]=step(C,Y[0],z,0);Y[1]=step(F,Y[1],z1,1);Y[1]=step(F,Y[1],z2,1)
            if (k+1)%sub==0:
                for j in range(2):movies[j].append(Y[j].copy())
        eps=np.array([realnoise(rng,len(X0),N)for _ in range(5)]);rows=[]
        for j in range(2):
            aT=endpoint(Y[j],coefs);h0,dh0,e0,ec0=a0;hT,dhT,eT,ecT=aT
            D=h0-hT+mom[j][:,0];E=h0+hT-mom[j][:,1];B=N0[2]+p0[j][2]-mom[j][:,2]
            S=e0-eT+D*E/2;Z=dh0-dhT+D*B/2
            centered=ec0-ecT+D[:,None]*(E[:,None]+B[:,None]*cs)/2
            # actual frozen camera Gaussian detector, explicit proper conjugate noise.
            film=np.array(movies[j]);z=film.copy()
            for key,sigma in [((1,0,0),.0007476619160650642),((1,1,0),.00043839161449976796),((1,2,0),.0002236587457687685)]:
                i=M.idx[key];jj=N-1-i;z[...,i]+=np.sqrt(sigma)*eps[...,i];z[...,jj]+=np.sqrt(sigma)*eps[...,jj]
            A=W.poly(z,True)[:,0]
            rows.append(np.c_[S,Z,centered,A,D])
        OUT.append(np.stack(rows))
    R=np.concatenate(OUT,axis=1);# train gauge solely variance, not camera target; freeze on first 1/3
    k=n//3;g=[];results=[]
    for l in range(2):
        tr=R[l,:k];c=-np.mean(tr[:,0]*tr[:,1])/np.mean(tr[:,1]**2);g.append(c);a=R[l,k:];S=a[:,0];Z=a[:,1];A=a[:,-2];test=np.c_[S,S+cs[1]*Z,S+c*Z,a[:,2:5]];cov=test*A[:,None]
        results.append(dict(c_opt=float(c),held=n-k,score_RMS=np.sqrt(np.mean(test**2,axis=0)).tolist(),score_SD=test.std(0,ddof=1).tolist(),score_mean=test.mean(0).tolist(),camera_witness_RMS=float(np.mean(A*A)**.5),score_witness_mean=cov.mean(0).tolist(),score_witness_SE=(cov.std(0,ddof=1)/np.sqrt(len(cov))).tolist(),null_witness_mean=float(np.mean(Z*A)),null_witness_SE=sd(Z*A)/np.sqrt(len(A))))
    # common-c optimum from coarse frozen training only for paired delta
    a=R[:,k:];U=a[:,:,0]+g[0]*a[:,:,1];D=U[1]-U[0];prod=U*a[:,:,-2];dprod=prod[1]-prod[0]
    out=dict(scope='actual original passive Gibbs initial states and numerical trapezoid paired continuum-film steps; approximate h/ell, no physical weak coefficient or confidence',seed=seed,n=n,train=k,held=n-k,h=[h,h/2],T=.016,frame=.004,proposal_count=p,cs=cs.tolist(),score_columns=['uncentered_transformed','fixed_c41.2_transformed','trained_variance_c_transformed','uncentered_refit_ell','fixed_c41.2_refit_ell','static_optimum_refit_ell'],results=results,common_c_paired_error_RMS=float(np.mean(D*D)**.5),common_c_paired_score_witness_delta=float(dprod.mean()),common_c_paired_score_witness_delta_SE=sd(dprod)/np.sqrt(len(dprod)),elapsed=time.time()-t)
    (here/'centered_weak_movie_pilot.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
    # preserve all diagnostic rows in text
    np.savez_compressed(here/f'centered_weak_movie_{seed}.npz',rows=R)
if __name__=='__main__':run()
