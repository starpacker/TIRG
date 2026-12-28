"""Actual known-Gibbs mathematics quadrature only. No trajectories or snapshots.
Reproduce frozen high conditional residual families; add signed PSD inverse interval.
Conditional spline and all integral values are nominal, not certified."""
from pathlib import Path
import sys,hashlib,json,time
OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent))
from passive_conditional_high_dual_qmc import *
from passive_conditional_dual_shell_R5 import expanded

def hashes(names):return {k:hashlib.sha256((OUT.parent/k).read_bytes()).hexdigest()for k in names}
def main(R):
 start=time.process_time();M=FieldStrang(R,PARAM[R][0],0,H).model;pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:]
 ex=expanded(M,pre) if R==5 else None
 roots=[];splines=[];met=[]
 for seed in ROOTS:
    X,lw,m=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw));spline,rec=conditional(M,seed);splines.append(spline);met.append(dict(seed=seed,ESS=float(1/(w@w)),conditional_ESS_min=min(rec['ESS']),proposal_mass=m))
    prim,dual,raw=gather_high(M,X,pre)
    if ex is not None:
      rows=[]
      for j in range(0,len(X),4):
        Y=X[j:j+4];B=drift(M,Y);P,A=decompose(M,Y,B);a,G=get(M,Y,ex);G=G[:,:len(ex[3]),:];G[:,:,M.i0]=0
        phi=np.einsum('nki,ni->nk',G,Y.conj()).real/3;Lp=np.einsum('nki,ni->nk',G,P.conj()).real
        rows.append([phi,Lp])
      phi=np.concatenate([q[0]for q in rows]);Lp=np.concatenate([q[1]for q in rows]);dual=[phi,Lp,None,None]
    roots.append((prim,dual,raw,w))
    print('R',R,'gathered',seed,flush=True)
 old=json.loads((OUT.parent/f'R{R}_passive_conditional_high_dual_qmc.json').read_text())['roots'];split=json.loads((OUT.parent/f'R{R}_passive_split_poisson_qmc.json').read_text())['roots']
 shell=json.loads((OUT.parent/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json').read_text())['roots']if R==5 else None
 eta=9+PARAM[R][0];result=[]
 for held in range(2):
    tr=1-held;d,v,z,w=roots[tr];dh,vh,zh,wh=roots[held];spline=splines[tr]
    p,aa,L0,Lt=d;co=np.empty((2,len(PAIRS),L0.shape[-1]))
    for cam in range(2):
      for k in range(len(PAIRS)):co[cam,k]=ls(L0[cam,:,k],p[cam,:,k],w)
    if R==5:
      y=z[:,1]+spline(z[:,0],1)-spline(z[:,0])*z[:,2];beta=ls(v[1],y,w)
      assert np.allclose(beta,shell[held]['beta'],rtol=1e-9,atol=1e-9)
    else:
      Ee=np.einsum('n,nij->ij',w,v[3]);b=-np.einsum('n,ni->i',w,v[2]);sd=np.sqrt(np.maximum(np.diag(Ee),1e-20));beta=np.linalg.solve(Ee/sd[:,None]/sd[None,:]+1e-5*np.eye(len(sd)),b/sd)/sd
      assert np.allclose(beta,old[held]['beta'],rtol=1e-9,atol=1e-9)
    p,aa,L0,Lt=dh;R0=p-np.einsum('cnki,cki->cnk',L0,co);rg=aa-np.einsum('cnki,cki->cnk',Lt-L0,co)
    assert np.max(abs(zh[:,0]))<=5.
    Fchi=zh[:,1]+spline(zh[:,0],1)-spline(zh[:,0])*zh[:,2];Rchi=Fchi-vh[1]@beta
    K=rg-(vh[0]@beta)[None,:,None]*R0;mean=np.einsum('n,cnk->ck',wh,K)
    m=np.array(split[held]['passive_held']['mean']);ctrl=mean-(m[...,2]-m[...,4])
    e1=float(np.sqrt(wh@(Rchi*Rchi)));e0=np.sqrt(np.einsum('n,cnk->ck',wh,R0*R0));dot=np.einsum('n,n,cnk->ck',wh,Rchi,R0)
    err=e0*e1/eta;C=dot/(4*eta);W=err/4;lower=ctrl+C-W;upper=ctrl+C+W;rawlower=mean+C-W;rawupper=mean+C+W
    ref=shell[held]if R==5 else old[held]
    assert np.allclose(err,ref['nominal_error'],rtol=1e-8,atol=1e-8)
    assert np.allclose(ctrl if R==5 else mean,ref['controlled']if R==5 else ref['corrected'],rtol=1e-8,atol=1e-8)
    result.append(dict(held=held,trial='shell' if R==5 else 'base',original_eta=eta,neutral_eta=2*eta,conditional_dual_RMS=e1,primal_RMS=e0.tolist(),signed_inner_product=dot.tolist(),original_error=err.tolist(),uncorrected_mean=mean.tolist(),controlled_mean=ctrl.tolist(),signed_center_shift=C.tolist(),signed_halfwidth=W.tolist(),raw_nominal_interval=np.stack([rawlower,rawupper],axis=-1).tolist(),controlled_nominal_interval=np.stack([lower,upper],axis=-1).tolist(),nominal_exclusion=(lower*upper>0).tolist(),raw_exclusion=(rawlower*rawupper>0).tolist(),
       residual_sample_mean=float(wh@Rchi),primal_sample_mean=np.einsum('n,cnk->ck',wh,R0).tolist(),Rchi_variance=float(wh@(Rchi**2)),R0_variance=np.einsum('n,cnk->ck',wh,R0**2).tolist(),beta=beta.tolist()))
    print('R',R,'root',held,'B corrected',ctrl[1,[2,4,5]].tolist(),'inner',dot[1,[2,4,5]].tolist(),'nominal signed brackets',np.stack([lower,upper],axis=-1)[1,[2,4,5]].tolist(),flush=True)
 names=['passive_conditional_high_dual_qmc.py','passive_conditional_dual_shell_R5.py','passive_split_poisson_qmc.py','passive_gibbs_qmc_preflight.py','static_active_triad_hodge.py','static_drift_moment_diagnostic.py','static_low_current_witness.py','field_strang_validation.py',f'R{R}_passive_conditional_high_dual_qmc.json',f'R{R}_passive_split_poisson_qmc.json']+(['R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json']if R==5 else [])
 out=dict(scope='nonperturbative known passive quartic Gibbs Sobol mathematical integral; same old rules, no time arrow or trajectory, conditional spline and integrals unverified',R=R,r=PARAM[R][0],u=M.u,g=M.g,N=M.N,roots=met,records=result,input_sha256=hashes(names),cpu_seconds=time.process_time()-start)
 (OUT/f'R{R}_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
