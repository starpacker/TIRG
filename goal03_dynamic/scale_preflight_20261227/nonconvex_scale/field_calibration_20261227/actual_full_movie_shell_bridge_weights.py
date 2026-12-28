"""Conditional Gaussian REFERENCE path integration for actual movie likelihood RN weight.
No actual physical dynamics propagated, no new observation acquisitions. Fixed mathematical nodes and old unordered x0.
Nested exact ref OU samples, conditional Gaussian Matheron bridge, common random numbers and antithetic."""
from actual_full_movie_bridge_preburn import *
from scipy.special import logsumexp
from field_strang_validation import realnoise
from actual_bridge_shell_reference import fit_ref

def physical_eval(M,G,X,mu,H0):
    # actual drift evaluated as a mathematical integrand only, no physical trajectory step.
    F,KF=M.field(np.stack([X,M.K*X]));sq,ab,cube=M.modes(np.stack([F*F,F*KF,F**3]))
    beta=M.g*(ab-.5*M.K*sq);b=-(M.K+float(M.rs[0]))*X-M.u/6*cube+beta;b[:,M.i0]+=H0
    Y=X.copy();Y[:,M.i0]-=mu;b0=-G.ar*Y
    U=.5*np.sum((M.K+float(M.rs[0]))*abs(X)**2,1)+M.u/24*np.mean(F**4,axis=(-3,-2,-1))-H0*X[:,M.i0].real
    U0=.5*np.sum(G.ar*abs(Y)**2,1)
    R=np.sum(abs(X)**2,1);div=np.sum(G.ar-G.K-float(M.rs[0]))-M.u*M.N/2*R
    pot=-.5*div-.25*(np.sum(abs(b)**2,1)-np.sum(abs(b0)**2,1))
    return beta,U-U0,pot

def sample_ref(G,mu,x,h,pre,nrep,rng):
    a=G.ar;nstep=round((pre+4*GAP)/h);z=np.empty((nstep+1,nrep,G.N),complex);z[0]=x[None];ee=np.exp(-a*h);var=-np.expm1(-2*a*h)/a
    for i in range(nstep):
        v=realnoise(rng,nrep//2,G.N);v=np.concatenate([v,-v]);Y=z[i].copy();Y[:,G.i0]-=mu;Y=ee*Y+np.sqrt(var)*v;Y[:,G.i0]+=mu;z[i+1]=Y
    # only reference OU is propagated, not actual b.
    return z

def bridge_pair(G,mu,x,pre,h,cam,y,nrep,rng):
    z=sample_ref(G,mu,x,h,pre,nrep,rng);ids=np.array([G.idx[p]for p in CAM[cam]]);neg=G.N-1-ids;a=np.repeat(G.ar[ids],2);ss=pre+GAP*np.arange(5);indices=np.rint(ss/h).astype(int)
    zn=to_real(z.reshape(-1,G.N)[:,ids]/S).reshape(len(z),nrep,6)
    noise=rng.normal(size=(5,nrep//2,6))*np.sqrt(NV);noise=np.concatenate([noise,-noise],axis=1);obs=zn[indices]+noise
    F=[];Ks=[]
    for i in range(len(z)):
        e,K,v,Et=cond_pre(a,i*h,pre);Ks.append(K)
    Ks=np.stack(Ks)
    for target in (y,y[::-1]):
        diff=target[:,None,:]-obs;dz=np.einsum('tij,jni->tni',Ks,diff)
        w=z.copy();v=zn+dz;w[:,:,ids]=(v[:,:,0::2]+1j*v[:,:,1::2])*S;w[:,:,neg]=w[:,:,ids].conj()
        F.append(w)
    return F

def action(M,G,W,mu,H0,h):
    steps,nrep,N=W.shape;pe=[];be=[];ue=[]
    for t in range(steps):
        b,u,p=physical_eval(M,G,W[t],mu,H0);be.append(b);ue.append(u);pe.append(p)
    pe=np.stack(pe);be=np.stack(be);ue=np.stack(ue);res=[]
    for k in (4,2,1):
        X=W[::k];b=be[::k];p=pe[::k];u=ue[::k];d=X[1:]-X[:-1]
        # beta divergence zero, Stratonovich trapezoid converges on exact ref bridge.
        area=.5*np.einsum('tni,tni->n',b[1:]+b[:-1],d.conj()).real
        integ=k*h*(.5*p[0]+p[1:-1].sum(0)+.5*p[-1])
        res.append(-.5*(u[-1]-u[0])+.5*area+integ)
    return np.stack(res)

def run(R,cam,nmovie=2,nrep=16,h=.001,pre=.04):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m
    ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.K[ids]+m,2);yn,lq,lp=math_nodes(a,8,202612290101+R);yn=yn[:nmovie];lq=lq[:nmovie]
    # Mathematical reference test points and exact same preceding detector.
    initial=[];pins=[];train=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];pins.append(rec['sha256'])
        # Fixed 4 records/root: middle snapshot all four chains, independent of value.
        initial.append(data[1,data.shape[1]//2,:,:]);train.append(np.concatenate([data[1,::4,c,:]for c in range(N)]))
    X=np.concatenate(initial);Xn=to_real(X[:,ids]/S);result=[];refs=[]
    for k in range(2):
        ar,mm,shell=fit_ref(M,train[1-k],H0);GG=copy.copy(G);GG.ar=ar;refs.append((GG,mm,shell))
    for iy,y in enumerate(yn):
        # forward/reverse exact conditional reference likelihood
        pref=[]
        for k in range(2):
            GG,mm,_=refs[k];aa=np.repeat(GG.ar[ids],2);pr=[]
            for ty in (y,y[::-1]):
                _,_,end,_=sequences(ty[None],aa);pr.append(evalg(prop(end,pre,aa),Xn[4*k:4*k+4])[0][0])
            pref.append(np.stack(pr,1))
        pref=np.concatenate(pref);rows=[]
        for ix,x in enumerate(X):
            # fixed independent mathematical random stream per y,x; two orientations share all draws.
            rng=np.random.default_rng(202612290800+R*10000+iy*100+ix);GG,mm,_=refs[ix//4];W=bridge_pair(GG,mm,x,pre,h,cam,y,nrep,rng)
            Z=[action(M,GG,z,mm,H0,h)for z in W];rows.append(np.stack(Z,1))
            print(R,cam,iy,ix,'math bridge Z mean',np.stack(Z,1)[-1].mean(1).tolist(),flush=True)
        Z=np.stack(rows) # x,mesh,dir,rep
        rr=np.exp(Z);rw=rr*pref[:,None,:,None]*np.exp(lp-lq[iy]);# ratio to math stationary ref likelihood
        out=[]
        for k in range(2):
            sl=slice(k*4,(k+1)*4);R0=rw[sl];# empirical x average, replica antithetic paired.
            stats=[]
            for j in range(3):
                w=R0[:,j];p=w[:,0].mean();q=w[:,1].mean();diff=w[:,0]-w[:,1]
                # Mathematics-only conditional replicate noise; antithetic pairs aggregated.
                d=(diff[:,:nrep//2]+diff[:,nrep//2:])/2
                mcse=np.sqrt(np.sum(d.var(1,ddof=1)/(nrep//2))/len(d)**2)
                z=Z[sl,j]
                ess=(np.sum(w,2)**2/np.sum(w*w,2))
                stats.append(dict(h=h*(4,2,1)[j],p_ratio=float(p),q_ratio=float(q),delta_ratio=float(p-q),mathematical_MC_SE=float(mcse),initial_record_SE=float(diff.mean(1).std(ddof=1)/2),ESS_by_x=ess.tolist(),mean_log_weight=z.mean((0,2)).tolist()))
            out.append(dict(root=SEEDS[R][k],levels=stats))
        print(R,cam,iy,'ratios',out,flush=True);result.append(dict(node=iy,math_ref_log_density=float(lq[iy]),stats=out,log_weight=Z.tolist()))
    (HERE/f'R{R}_{cam}_actual_full_movie_shell_bridge_weights.json').write_text(json.dumps(dict(R=R,H=H0,cam=cam,pre=pre,nrep=nrep,nmovie=nmovie,pins=pins,scope='REFERENCE conditional Gaussian mathematical paths only; actual drift integrand Girsanov; nested mesh nominal, no new physical acquisition or strict numerator',nodes=result),indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3])if len(sys.argv)>3 else 2,int(sys.argv[4])if len(sys.argv)>4 else 16)
