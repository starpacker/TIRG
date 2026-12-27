"""Exploratory quadratic field-coordinate reanalysis of existing static snapshots.
No new trajectories, no altered simulator/camera, no R6 or arrow.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,CAM,drift
from pathlib import Path
import numpy as np,json,hashlib
from scipy.fft import fftn
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def precompute(M,ps):
    ps=[tuple(p) for p in ps]
    pairs=[(p,tuple(-a for a in p)) for p in ps]
    src=np.array([s for pair in pairs for s in pair],int)
    d=M.keys[:,None,:]-src[None,:,:]
    ids=np.array([[M.idx.get(tuple(t),-1) for t in row] for row in d],int)
    mod=d%M.P
    E=np.zeros((M.N,len(src)),complex)
    for j,p in enumerate(src):E[M.idx[tuple(p)],j]=1
    return ps,src,d,ids,mod,E
def realcols(A):
    return np.stack([(A[...,j]+A[...,j+1])/np.sqrt(2) if c==0 else 1j*(A[...,j]-A[...,j+1])/np.sqrt(2) for j in range(0,A.shape[-1],2) for c in [0,1]],axis=-1)
def inner(A,B):
    return np.einsum('bni,bnj->bij',A.conj(),B,optimize=True).real
def measures(M,X,pre):
    g,u=M.g,M.u;K=M.K;kap=M.kap
    Y=M.field(X);KY=M.field(X*K)
    sq=M.modes(Y*Y);cube=M.modes(Y**3)
    F=M.modes(Y*KY)-.5*K*sq
    R=-float(M.rs[0])*X-u*cube/6;R[:,M.i0]+=float(M.hs[0])
    b=drift(M,X);psi=X+g*sq/2
    Lpsi=b+g*M.modes(Y*M.field(b));Lpsi[:,M.i0]+=g*M.N
    rhs=-K*psi+R+g*M.modes(Y*M.field(R))+g*g*M.modes(Y*M.field(F));rhs[:,M.i0]+=g*M.N
    error=float(np.max(abs(Lpsi-rhs)))
    fullsq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
    out={}
    for cam,info in pre.items():
        ps,src,d,ids,mod,E=info;ok=ids>=0
        MX=np.zeros((len(X),M.N,len(src)),complex)
        MX[:,ok]=X[:,ids[ok]]
        M2=fullsq[...,mod[:,:,0],mod[:,:,1],mod[:,:,2]]
        Ec=realcols(E[None,:,:]);Efull=np.broadcast_to(Ec,(len(X),*Ec.shape[1:]))
        MXc=realcols(MX);M2c=realcols(M2)
        J=Efull+g*MXc;G=inner(J,J)
        common=1+2*g*X[:,M.i0].real+g*g*np.sum(abs(X)**2,axis=1)
        res=G-common[:,None,None]*np.eye(G.shape[-1])
        off=res-np.eye(res.shape[-1])*np.diagonal(res,axis1=1,axis2=2)[:,None,:]
        comm=inner(MXc,M2c)-inner(M2c,MXc)
        Klow=np.repeat([9*np.dot(p,p) for p in ps],2)
        lowM=inner(Efull,MXc)
        direct=-2*g*(Klow[:,None]-Klow[None,:])[None,:,:]*lowM
        corrected=-g*u*comm
        # FD-free direct formula for order-g skew after coordinate transform:
        DF=MX*(-18*np.sum(d*src[None,:,:],axis=2))[None,:,:]
        DFc=realcols(DF)
        Db0c=-(K[:,None]+float(M.rs[0]))[None,:,:]*Efull-u/2*M2c
        # [M,Db0]_{low} from Hermitian columns.
        comm_b0=inner(MXc,Db0c)-inner(Db0c,MXc)
        df_low=inner(Efull,DFc)
        transformed=g*(df_low-np.swapaxes(df_low,1,2)+2*comm_b0)
        skew_error=float(np.max(abs(transformed-corrected)))
        # Complex e_p column loss into modes outside the ball.
        loss=(np.sum(abs(X)**2,axis=1)[:,None]-np.sum(abs(MX)**2,axis=1))/kap
        # Pair KL between original and transformed same latent movie: real norm squared/2.
        ids_p=[M.idx[p] for p in ps];ss=np.array([NOISE[int(9*np.dot(p,p))] for p in ps])
        sqp=abs(sq[:,ids_p])**2
        kl_one=np.sum(g*g*sqp/(4*ss[None,:]),axis=1)
        out[cam]=np.column_stack([kl_one,np.sum(abs(X[:,ids_p])**2/ss,axis=1),
         *[sqp[:,i] for i in range(len(ps))],
         np.sum(res**2,axis=(1,2)),np.sum(off**2,axis=(1,2)),
         np.sum(direct**2,axis=(1,2))/kap**4,np.sum(corrected**2,axis=(1,2))/kap**4,
         np.mean(loss,axis=1),np.max(loss,axis=1)])
        out[cam+'_skew_error']=skew_error
    return out,error
def analyze(R):
    from static_drift_moment_diagnostic import FieldStrang
    r,H0=PARAM[R];M=FieldStrang(R,r,H0,H).model
    pre={cam:precompute(M,ps) for cam,ps in CAM.items()}
    roots=[];drift_errors=[];skew_errors=[]
    for seed in SEEDS[R]:
        src=HERE/f"R{R}_static_drift_{seed}_snapshots.npz"
        rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text())
        assert rec["sha256"]==sha(src)
        a=np.load(src)["snapshots"];levs=[]
        for level in range(2):
            chains=[]
            for c in range(N):
                d={k:[] for k in CAM}
                for j in range(0,a.shape[1],8):
                    out,e=measures(M,a[level,j:j+8,c,:],pre)
                    drift_errors.append(e)
                    for cam in CAM:
                        d[cam].append(out[cam]);skew_errors.append(out[cam+'_skew_error'])
                chains.append([np.concatenate(d[cam],axis=0).mean(0) for cam in CAM])
            levs.append(chains)
        roots.append(levs)
    x=np.concatenate(roots,axis=1);point=x.mean(1)
    jk=np.array([np.delete(x,c,axis=1).mean(1) for c in range(x.shape[1])])
    se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
    d=jk[:,1]-jk[:,0];dse=np.sqrt((len(jk)-1)/len(jk)*((d-d.mean(0))**2).sum(0))
    out=dict(scope="exploratory same six frozen static snapshot roots, no trajectory/arrow, no Gate D",
      R=R,columns=["one_frame_gaussian_comparison_KL_bound","white_complex_signal_energy",
      "composite_X2_energy_p1","composite_X2_energy_p2","composite_X2_energy_p3",
      "metric_residual_common_Frob2","metric_offdiag_Frob2","direct_curl_physical_Frob2",
      "order_g_transformed_additive_drift_curl_physical_Frob2","mean_boundary_phi_column_loss","max_boundary_phi_column_loss"],
      axes=["coarse/fine","camera A/B","columns"],point=point.tolist(),chain_jackknife_SE=se.tolist(),
      paired_delta=(point[1]-point[0]).tolist(),paired_delta_SE=dse.tolist(),
      max_generator_identity_error=max(drift_errors),max_order_g_skew_identity_error=max(skew_errors))
    assert max(drift_errors)<1e-8 and max(skew_errors)<1e-8
    (HERE/f"R{R}_static_quadratic_field_redefinition.json").write_text(json.dumps(out,indent=2)+"\n")
    print(R,"fine",point[1].tolist(),"SE",se[1].tolist(),"max errors",max(drift_errors),max(skew_errors),flush=True)
if __name__=="__main__":
    for R in PARAM:analyze(R)

