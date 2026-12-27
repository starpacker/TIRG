"""Price actual parabolic adjoint negative term, bounded cutoff tests and symmetric gradient Hodge bound.
No new acquisition; all plug-in moments from prior unordered static roots.
"""
from static_finite_gap_shell_krylov import *
from static_active_triad_hodge import HERE
GAMMAS=(.03,.07,.15,.3,.6,1.2)
def rmax(k,g):
    return 1. if k==0 else (k/(2*g*np.e))**(k/2)
def sup_grad(cam,rates):
    # Global bound in orthonormal real Fourier coordinates, fixed z normalizations.
    scale=np.max(1/(np.sqrt(2)*S));deg=int(abs(CLOSURE[cam]).sum());out=[]
    for i in range(4):
        vals=[]
        for q in GAMMAS:
            if i<3:
                const=2*D[i]/rates[i];v=2*rmax(1,q)+2*q*(rmax(3,q)+const*rmax(1,q))
            else:v=deg*rmax(deg-1,q)+2*q*rmax(deg+1,q)
            vals.append(scale*v)
        out.append(vals)
    return np.array(out)
def wcross(M,X,B,cam):
    d,g,cuts=eval_shell_gap(M,X,B,cam,return_samples=True);n=d.shape[-1]//2
    ids=[M.idx[p]for p in CAM[cam]];z=X[:,ids]/S;bb=B[:,ids]/S
    rr=(abs(z)**2).sum(1);Rdot=(2*np.real(z.conj()*bb)+4*D).sum(1)
    Z,_=full_gradient(M,X,cam);gR=2*to_real(z)@Z;gR2=np.sum(gR*gR,axis=1)
    f=d[:,:,0];Lf=d[:,:,n];gf=g[:,:,0,:];cross=np.einsum('nfj,nj->nf',gf,gR)
    vals=[]
    for q in GAMMAS:
        e=np.exp(-q*rr)
        gw=e[:,None,None]*(gf-q*f[...,None]*gR[:,None,:])
        Lw=e[:,None]*(Lf-q*f*Rdot[:,None]+q*q*f*gR2[:,None]-2*q*cross)
        Hx=np.einsum('nfbj,nfj->fb',g,gw)/len(X)
        vals.append(np.concatenate([np.mean(Lw**2,axis=0)[:,None],np.mean(np.sum(gw*gw,axis=2),axis=0)[:,None],Hx],axis=1))
    return np.stack(vals,axis=1) # feat,gamma,Lw²,Ew, cross
def audit(C,E,Z,rates,mat,Jup,points,t=.004):
    n=C.shape[-1]//2;q,w=leggauss(40);s=t*(q+1)/2;w=w*t/2;out=[]
    for cam in range(2):
        D0=mat[cam,0];V=np.array([[expm(z*m)[:,0]for m in D0]for z in s]);Vd=np.einsum('fij,tfj->tfi',D0,V)
        R=np.concatenate([Vd,-V],axis=2);A=np.concatenate([Vd,V],axis=2)
        M=np.array([C[cam,i,i]for i in range(4)])
        r=np.maximum(0,np.einsum('tfi,fij,tfj->tf',R,M,R));a=np.maximum(0,np.einsum('tfi,fij,tfj->tf',A,M,A));en=np.maximum(0,np.einsum('tfi,fij,tfj->tf',V,E[cam],V))
        sup=sup_grad(list(CAM)[cam],rates[cam]);Hup=np.sqrt(Z[cam,:,:,0])+Jup*sup;Ew=Z[cam,:,:,1];cross=Z[cam,:,:,2:]
        cases=[]
        for i in range(3):
            j=3;res=[]
            for m in (.25,.5,1.,2.,4.):
                lam=m/t;z0=2*Vd-2*lam*V
                num=np.maximum(0,abs(np.einsum('tfi,fgi->tfg',z0,cross))-np.sqrt(r[:,:,None])*Hup[None,:,:])
                neg=(num*num/(lam*Ew[None,:,:]+Hup[None,:,:]**2))/lam
                neg=neg.max(axis=2)
                base=a/lam+4*en;new=np.maximum(0,base-neg)
                fwd=np.sqrt(np.einsum('t,tf->f',w*np.exp(2*lam*(t-s)),r/lam))
                rev=np.sqrt(np.einsum('t,tf->f',w*np.exp(-2*lam*s),base));revnew=np.sqrt(np.einsum('t,tf->f',w*np.exp(-2*lam*s),new))
                old=rev[i]*fwd[j]+rev[j]*fwd[i];nw=revnew[i]*fwd[j]+revnew[j]*fwd[i]
                res.append([m,float(old),float(nw),float((1-revnew[i]/rev[i])),float((1-revnew[j]/rev[j]))])
            old=min(a[1]for a in res);nw=min(a[2]for a in res);p=points[cam,i]
            cases.append(dict(point=float(p),old=float(old),new=float(nw),reduction=float(1-nw/old),nominal_separate=bool(abs(p)>nw),lambda_results=res))
        out.append(cases)
    return out
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()]
    Mo=np.load(HERE/f'R{R}_static_finite_gap_shell_moments.npz');C,E=Mo['C'],Mo['E']
    tri=json.loads((HERE/f'R{R}_static_active_triad_hodge.json').read_text())['roots'];bil=json.loads((HERE/f'R{R}_static_finite_gap_bilinear_control.json').read_text())['roots'];roots=[];pins=[]
    for held,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots']
        mat=fit(C[1-held,1].mean(0),E[1-held,1].mean(0),rates);lev=[]
        for l in (0,1):
            rows=[]
            for c in range(N):
                X=snap[l,:,c,:]
                for k in range(0,len(X),10):
                    Y=X[k:k+10];B=drift(M,Y);rows.append([wcross(M,Y,B,cam)for cam in CAM])
            Z=np.mean(rows,axis=0)
            Jup=np.sqrt(np.mean(np.array(tri[held]['coarse_fine_chain_norm2'][l])[:,2]));point=np.array(bil[held]['coarse_fine'][l]['mean'])[...,2]
            out=audit(C[held,l].mean(0),E[held,l].mean(0),Z,rates,mat,Jup,point)
            lev.append(dict(current_sq_nominal=float(Jup*Jup),results=out,w_moments=Z.tolist()))
        roots.append(lev)
        print(R,held,'B previous/new/point',[ (q['old'],q['new'],q['point'])for q in lev[1]['results'][1]],flush=True)
    (HERE/f'R{R}_static_reverse_negative_price.json').write_text(json.dumps(dict(R=R,scope='bounded cutoff test lower of adjoint negative term; old static moments and trial Hodge upper plug-in, not population certificate, true .004 gap',raw_sha256=pins,gammas=GAMMAS,roots=roots),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
