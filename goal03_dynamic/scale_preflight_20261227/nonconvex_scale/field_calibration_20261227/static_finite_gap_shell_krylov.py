"""Physics-resolved static Galerkin trial; no sampled time order or new physical calls."""
from static_finite_gap_krylov import *
from static_neutral_skew_passive_poisson import decompose

def component_rows(M,X,B,cam):
    ps=CAM[cam];ids=[M.idx[p]for p in ps];ix=np.arange(M.i0+1,M.N);im=M.N-1-ix
    a=float(M.m[0]-M.rs[0]);N0=len(X)
    Z,_=full_gradient(M,X,cam);zn=np.repeat(2*S*S,2)
    def cv(C):
        o=np.zeros((len(C),M.N),complex);o[:,0]=C[:,M.i0];o[:,1::2]=(C[:,ix]+C[:,im])/np.sqrt(2);o[:,2::2]=1j*(C[:,ix]-C[:,im])/np.sqrt(2);return o
    rows=[(to_real(a*X[:,ids]/S),to_real(a*B[:,ids]/S),np.broadcast_to(a*Z,(N0,*Z.shape)))]
    cuts=sorted(set([45,min(90,int(M.K.max())),int(M.K.max())]));last=[None,None]
    for cut in cuts:
        mask=M.K<=cut;ns=int(mask.sum());Xs=X*mask
        F,KF,FB,KFB=M.field(np.stack([Xs,Xs*M.K,B*mask,B*mask*M.K]))
        p,pb,ab,sq,abv,sqv=M.modes(np.stack([F**3,F*F*FB,F*KF,F*F,FB*KF+F*KFB,F*FB]))
        drs=[to_real(-M.u/6*p[:,ids]/S),to_real(M.g*(ab[:,ids]-.5*M.K[ids]*sq[:,ids])/S)]
        ls=[to_real((-M.u/2*pb[:,ids]-M.u*ns*X[:,ids])/S),to_real(M.g*(abv[:,ids]-M.K[ids]*sqv[:,ids])/S)]
        sh=fftn(F*F,axes=(-3,-2,-1))/M.P**3
        jac=[[],[]]
        for i,p0 in enumerate(ps):
            diff=np.array(p0)-M.keys;inds=np.array([M.idx.get(tuple(v),-1)for v in diff]);cc=np.zeros_like(X);ok=inds>=0;cc[:,ok]=Xs[:,inds[ok]];m=diff%M.P
            Cp=-M.u/2*sh[:,m[:,0],m[:,1],m[:,2]]*mask
            Ca=M.g*(M.K+9*(diff*diff).sum(1)-M.K[ids[i]])*cc*mask
            for j,c in enumerate((Cp,Ca)):
                q=cv(c)/S[i];jac[j].extend([q.real,q.imag])
        for j in range(2):
            cur=(drs[j],ls[j],np.stack(jac[j],axis=1))
            rows.append(cur if last[j] is None else tuple(x-y for x,y in zip(cur,last[j])))
            last[j]=cur
    # exact component sums against previous verified full generator and Jacobian:
    x,b,dr,Ldr,J=parts(M,X,B,cam);_,Jfull=full_gradient(M,X,cam)
    assert np.allclose(sum(q[0]for q in rows),dr,atol=1e-8)
    assert np.allclose(sum(q[1]for q in rows),Ldr,atol=1e-7)
    assert np.allclose(sum(q[2]for q in rows),Jfull,atol=1e-8)
    return x,b,Z,zn,rows,cuts
def eval_shell_gap(M,X,B,cam,return_samples=False):
    x,b,Z,zn,rows,cuts=component_rows(M,X,B,cam)
    rates=tuple(float(M.K[M.idx[p]]+M.m[0])for p in CAM[cam])
    a=np.r_[2*np.array(rates),np.dot(abs(CLOSURE[cam]),rates)]
    data=[];gr=[]
    for i,fun in enumerate(obs_basis(cam,rates)):
        qq=np.stack([np.broadcast_to(v,(len(X),))for v in fun(*x.T)],axis=1)
        f=qq[:,0];C=qq[:,1:7];Jc=qq[:,7:43].reshape(len(X),6,6);lap=qq[:,43:]
        LC=np.einsum('nij,nj->ni',Jc,b)+lap
        R=[];LR=[];G=[]
        for dr,Ldr,Jfull in rows:
            J=(Jfull@Z.T)*zn
            R.append(np.einsum('ni,ni->n',C,dr))
            LR.append(np.einsum('ni,ni->n',LC,dr)+np.einsum('ni,ni->n',C,Ldr)+2*np.einsum('nij,nij,j->n',Jc,J,np.repeat(D,2)))
            G.append(np.einsum('ni,nij->nj',C,Jfull)+np.einsum('ni,nij->nj',dr,Jc)@Z)
        psi=np.stack([f]+R+[np.ones(len(X))],axis=1);Lpsi=np.stack([-a[i]*f+sum(R)]+LR+[np.zeros(len(X))],axis=1)
        grad=np.stack([C@Z]+G+[np.zeros_like(G[0])],axis=1)
        data.append(np.concatenate([psi,Lpsi],axis=1));gr.append(grad)
    d=np.stack(data,axis=1);g=np.stack(gr,axis=1)
    if return_samples:return d,g,cuts
    C=np.einsum('nfi,ngj->fgij',d,d)/len(X);E=np.einsum('nfik,nfjk->fij',g,g)/len(X)
    return C,E,cuts
def fit(C,E,rates):
    # static basis generator matrices, exact first column and constant column
    n=C.shape[-1]//2;out=[]
    for cam in range(2):
        a=np.r_[2*np.array(rates[cam]),np.dot(abs(CLOSURE[list(CAM)[cam]]),rates[cam])]
        plus=[];minus=[]
        for i in range(4):
            M=C[cam,i,i,:n,:n];B=C[cam,i,i,:n,n:];en=E[cam,i]
            s=np.maximum(np.sqrt(np.diag(M)),1e-18)
            G=M/s[:,None]/s[None,:];reg=1e-6*np.eye(n);reg[-1,-1]=0
            inv=np.linalg.inv(G+reg)/s[:,None]/s[None,:]
            P=inv@B;P[:,0]=np.r_[-a[i],np.ones(n-2),0];P[:,-1]=0.
            K=(B-B.T)/2;K[:,-1]=K[-1,:]=0
            N=inv@(-en-K);N[:,-1]=0.
            plus.append(P);minus.append(N)
        out.append([plus,minus])
    return np.array(out)

def audit(C,E,rates,mat,Jctrl,t,dualchoice):
    n=C.shape[-1]//2;q,w=leggauss(40);s=t*(q+1)/2;w=w*t/2;out=[]
    for cam in range(2):
        D=mat[cam,0];A=mat[cam,dualchoice]
        U=np.array([[expm(z*m)[:,0]for m in D]for z in s]);V=np.array([[expm(z*m)[:,0]for m in A]for z in s]);UT=np.array([expm(t*m)[:,0]for m in D])
        Ud=np.einsum('fij,tfj->tfi',D,U);Vd=np.einsum('fij,tfj->tfi',A,V)
        Ru=np.concatenate([Ud,-U],axis=2);Rv=np.concatenate([Vd,V],axis=2)
        M=np.array([C[cam,i,i]for i in range(4)])
        ru=np.maximum(0,np.einsum('tfi,fij,tfj->tf',Ru,M,Ru));rv=np.maximum(0,np.einsum('tfi,fij,tfj->tf',Rv,M,Rv))
        energy=np.maximum(0,np.einsum('tfi,fij,tfj->tf',V,E[cam],V))
        cases=[]
        for i in range(3):
            j=3;cv=C[cam,i,j];Jraw=cv[0,n]-cv[n,0]
            first=cv[0,:n]@UT[j]-UT[i]@cv[:n,0]
            d1=np.einsum('ti,ij,tj->t',V[::-1,i],cv[:n],Ru[:,j]);d2=np.einsum('ti,ij,tj->t',Ru[:,i],cv[:,:n],V[::-1,j])
            trial=first-np.dot(w,d1-d2)+t*(Jctrl[cam,i]-Jraw)
            cand=[]
            for m in (.25,.5,1.,2.,4.):
                lam=m/t
                # tighter squared score-free reverse bound; stationary exact algebra
                dv=np.sqrt(np.einsum('t,tf->f',w*np.exp(-2*lam*s),rv/lam+4*energy))
                fu=np.sqrt(np.einsum('t,tf->f',w*np.exp(2*lam*(t-s)),ru/lam))
                cand.append([m,float(dv[i]*fu[j]+dv[j]*fu[i])])
            best=min(x[1]for x in cand)
            cases.append(dict(trial=float(trial),product_error_nominal=best,nominal_sign_certified=bool(abs(trial)>best),candidate_errors=cand,forward_residual_rms=np.sqrt(np.einsum('t,tf->f',w,ru)/t).tolist()))
        out.append(cases)
    return out
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;prior=json.loads(gzip.decompress((HERE/f'R{R}_static_neutral_skew_second_control.json.gz').read_bytes()))['results'];rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()];roots=[];pins=[]
    for root,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];lev=[]
        for l in range(2):
            ch=[]
            for c in range(N):
                X=snap[l,:,c,:];cc=[];ee=[];weights=[]
                for j in range(0,len(X),10):
                    Y=X[j:j+10];B=drift(M,Y);o=[eval_shell_gap(M,Y,B,cam)for cam in CAM];cuts=o[0][2];cc.append([q[0]for q in o]);ee.append([q[1]for q in o]);weights.append(len(Y))
                ch.append([np.average(cc,axis=0,weights=weights),np.average(ee,axis=0,weights=weights)])
            lev.append(ch)
        roots.append(lev)
    C=np.array([[np.array([c[0]for c in lev])for lev in root]for root in roots]);E=np.array([[np.array([c[1]for c in lev])for lev in root]for root in roots])
    np.savez_compressed(HERE/f'R{R}_static_finite_gap_shell_moments.npz',C=C,E=E,cuts=cuts)
    out=[]
    for held in range(2):
        mat=fit(C[1-held,1].mean(0),E[1-held,1].mean(0),rates);lev=[]
        for l in range(2):
            f=prior[1-held]['coarse_fine'][l];J=(np.array(f['mean'])*np.array(f['normalization'])[...,None])[:,[2,4,5],1]
            lev.append([{str(t):audit(C[held,l].mean(0),E[held,l].mean(0),rates,mat,J,t,choice)for t in (.004,.001,.00025)}for choice in (0,1)])
        out.append(dict(held_root=held,matrix=mat.tolist(),coarse_fine=lev))
        print(R,held,cuts,'B fixed gap trial/err both duals',[[[q['trial'],q['product_error_nominal']]for q in lev[1][d]['0.004'][1]]for d in (0,1)],flush=True)
    (HERE/f'R{R}_static_finite_gap_shell_krylov.json').write_text(json.dumps(dict(R=R,scope='old unordered static only, separate passive/active shell generator trial fitted on other root; all signed quantities and bounds nominal',raw_sha256=pins,cuts=cuts,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
