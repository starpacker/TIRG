"""Exact mean of nested trapezoid Girsanov log action on conditional reference Gaussian path.
Control variate for paired signed likelihood; mathematical bridge only."""
from actual_full_movie_bridge_weights import *
def cond_means(M,G,obj,X,y,cam,h,pre):
    ids=np.array([G.idx[p]for p in CAM[cam]]);neg=G.N-1-ids;ar=G.K+G.m[0];a=np.repeat(ar[ids],2);Xn=to_real(X[:,ids]/S);mu=obj.mu;n=len(X);ny=len(y);tt=np.arange(round((pre+4*GAP)/h)+1)*h
    allm=[];allb=[];allu=[];allp=[]
    for t in tt:
        e,K,v,Et=cond_pre(a,t,pre);vr=1/ar*(-np.expm1(-2*ar*t));vr[ids]=v[0::2]*(2*S*S);vr[neg]=vr[ids];cf=obj.coeff(vr)
        B=y[:,None,:,:]-Xn[None,:,None,:]*e.T[None,None]
        mn=Et[None,None]*Xn[None]+np.einsum('if,nkfi->nki',K,B)
        mean=np.broadcast_to(X[None],(ny,n,G.N)).copy();mean[:,:,G.i0]-=mu;mean*=np.exp(-ar*t);mean[:,:,G.i0]+=mu
        mean[:,:,ids]=(mn[:,:,0::2]+1j*mn[:,:,1::2])*S;mean[:,:,neg]=mean[:,:,ids].conj();Z=mean.reshape(-1,G.N)
        bs=[];us=[];ps=[];sv=vr.sum()
        for i in range(0,len(Z),6):
            z=Z[i:i+6];em,esq=obj.evaluate(z,vr,cf);F,KF=M.field(np.stack([z,M.K*z]));sq,ab=M.modes(np.stack([F*F,F*KF]));beta=M.g*(ab-.5*M.K*sq);beta[:,M.i0]+=M.g*(M.K@vr)
            norm=np.sum(abs(z)**2,1);vnorm=norm+sv;F4=np.mean(F**4,axis=(-3,-2,-1))+6*sv*norm+3*sv*sv
            U=.5*((abs(z)**2+vr)@(M.K+float(M.rs[0])))+M.u/24*F4-obj.H0*z[:,M.i0].real
            Y=z.copy();Y[:,M.i0]-=mu;U0=.5*((abs(Y)**2+vr)@ar);b0=-ar*Y
            # Diagonal trace of active cancels in each real pair; cubic trace gives common scalar.
            cross=np.sum((b0.conj()*em).real,1)-(ar@vr)*(G.m[0]-float(M.rs[0])-M.u*vnorm/2)
            div=M.N*(G.m[0]-float(M.rs[0])-M.u*vnorm/2);pot=-.5*div-.25*(2*cross+esq)
            bs.append(beta);us.append(U-U0);ps.append(pot)
        allm.append(mean);allb.append(np.concatenate(bs).reshape(ny,n,G.N));allu.append(np.concatenate(us).reshape(ny,n));allp.append(np.concatenate(ps).reshape(ny,n))
    m,b,u,p=map(np.asarray,(allm,allb,allu,allp));out=[]
    for k in (4,2,1):
        M0=m[::k];B0=b[::k];U0=u[::k];P0=p[::k]
        area=.5*np.einsum('tyni,tyni->yn',B0[1:]+B0[:-1],(M0[1:]-M0[:-1]).conj()).real
        integ=k*h*(.5*P0[0]+P0[1:-1].sum(0)+.5*P0[-1]);out.append(-.5*(U0[-1]-U0[0])+.5*area+integ)
    return np.stack(out,axis=2)
def exact_for_pilot(R,cam,nmovie=2,h=.001,pre=.04):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;obj=Moments(M,G,mu,H0);ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.K[ids]+m,2)
    yn,lq,lp=math_nodes(a,8,202612290101+R);yn=yn[:nmovie];lq=lq[:nmovie];initial=[]
    for seed in SEEDS[R]:
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';data=np.load(path)['snapshots'];initial.append(data[1,data.shape[1]//2,:,:])
    X=np.concatenate(initial);means=[cond_means(M,G,obj,X,y,cam,h,pre)for y in (yn,yn[:,::-1])]
    # node, x, mesh, dir
    J=np.stack(means,3);(HERE/f'R{R}_{cam}_actual_bridge_discrete_log_control.json').write_text(json.dumps(dict(R=R,cam=cam,h=h,pre=pre,nmovie=nmovie,scope='exact conditional discrete mathematical Gaussian mean of log RN trapezoid action',mean=J.tolist()),indent=2)+'\n');print('exact means',J[:,:,-1].mean((0,1)),flush=True)
def audit(R,cam):
    j=np.array(json.loads((HERE/f'R{R}_{cam}_actual_bridge_discrete_log_control.json').read_text())['mean']);d=json.loads((HERE/f'R{R}_{cam}_actual_full_movie_bridge_weights.json').read_text());pre=d['pre'];nmovie=len(d['nodes']);nrep=d['nrep']
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.K[ids]+m,2);yn,lq,lp=math_nodes(a,8,202612290101+R)
    X=[]
    for seed in SEEDS[R]:
        dat=np.load(HERE/f'R{R}_static_drift_{seed}_snapshots.npz')['snapshots'];X.append(dat[1,dat.shape[1]//2,:,:])
    X=np.concatenate(X);Xn=to_real(X[:,ids]/S);rows=[]
    for iy in range(nmovie):
        Z=np.array(d['nodes'][iy]['log_weight']);J=j[iy];pre0=[]
        for ty in (yn[iy],yn[iy,::-1]):
            _,_,end,_=sequences(ty[None],a);pre0.append(evalg(prop(end,pre,a),Xn)[0][0]*np.exp(lp-lq[iy]))
        pref=np.stack(pre0,1);rw=np.exp(Z)*pref[:,None,:,None]
        # paired antithetic expectation, use fixed exact linear exponential Taylor control and independent fitted linear control
        zc=Z-J[:,:,:,None];C=zc*pref[:,None,:,None];D=rw[:,:,0]-rw[:,:,1];F=np.stack([C[:,:,0],-C[:,:,1]],3)
        F=(F[:,:,:nrep//2]+F[:,:,nrep//2:])/2;D=(D[:,:,:nrep//2]+D[:,:,nrep//2:])/2
        rec=[]
        for k in range(2):
            sl=slice(4*k,4*k+4);root=[]
            for g in range(3):
                y0=D[sl,g];X0=F[sl,g];cv=np.exp(J[sl,g,:]);fixed=y0-np.einsum('nki,ni->nk',X0,cv)
                # Cross-fit mathematical replica folds; intercept by initial x, never mix with held fold.
                pred=np.empty_like(y0)
                for f in (0,1):
                    hold=np.arange(y0.shape[1])%2==f
                    x=X0[:,~hold];z=y0[:,~hold];x=x-x.mean(1,keepdims=True);z=z-z.mean(1,keepdims=True);x=x.reshape(-1,2);z=z.ravel()
                    st=np.maximum(np.sqrt(np.mean(x*x,0)),1e-20);A=x/st
                    beta=np.linalg.solve(A.T@A+1e-3*len(A)*np.eye(2),A.T@z)/st
                    pred[:,hold]=y0[:,hold]-X0[:,hold]@beta
                def v(z):return dict(delta=float(z.mean()),MC_SE=float(np.sqrt(np.sum(z.var(1,ddof=1)/z.shape[1])/len(z)**2)),initial_SE=float(z.mean(1).std(ddof=1)/2))
                root.append(dict(mesh=g,mean_log_error=float(np.mean(Z[sl,g]-J[sl,g,:,None])),raw=v(y0),fixed=v(fixed),crossfit=v(pred)))
            rec.append(root)
        rows.append(rec);print('CV',R,iy,rec,flush=True)
    (HERE/f'R{R}_{cam}_actual_bridge_discrete_log_cv_audit.json').write_text(json.dumps(dict(R=R,cam=cam,scope='exact mean zero conditional log action controls with antithetic and mathematical replica crossfit; no physical acquisition or strict numerator',nodes=rows),indent=2)+'\n')
if __name__=='__main__':
    if len(sys.argv)>3 and sys.argv[3]=='audit':audit(int(sys.argv[1]),sys.argv[2])
    else:exact_for_pilot(int(sys.argv[1]),sys.argv[2])
