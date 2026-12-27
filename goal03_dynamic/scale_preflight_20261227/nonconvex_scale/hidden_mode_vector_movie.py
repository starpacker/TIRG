"""Actual R3 passive movie: vectorized exact hidden-mode ADJ conditional nulls.
Numerical passive trapezoid; no physical weak coefficient, finite-g or scale inference."""
from centered_weak_movie_pilot import *
from scipy.linalg import lstsq
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
def adj(X,w):
    F,KF,W,KW=M.field(np.stack([X,K*X,w,K*w]))
    return M.modes(KF*W)+K*M.modes(F*W)-M.modes(F*KW)
def calc(X):
    F,KF=M.field(np.stack([X,K*X]))
    b=M.modes(F*KF)-.5*K*M.modes(F*F);B=-(1+K)*X-M.modes(F**3)/6
    Bf,KBF,bf=M.field(np.stack([B,K*B,b]))
    LB=-(1+K)*B-M.modes(F*F*Bf)/2-N*X
    grad_d=M.modes(KF*Bf)+K*M.modes(F*Bf)-M.modes(F*KBF) -(1+K)*b-M.modes(F*F*bf)/2
    return b,dot(b,B),B,LB,grad_d
def endscore(X):
    b,B,odd,even=features(X);h,dh,Lh=apply(odd,c1);ell,de,Le=apply(even,c2)
    return h,dh,ell,de
# Exact original A kernel: two real phases per retained Fourier pair.
vis=np.zeros(N,bool)
for key in [(1,0,0),(1,1,0),(1,2,0)]:
    i=M.idx[key];vis[i]=vis[N-1-i]=True
masks=[(K==k)&(~vis) for k in np.unique(K)];masks=[v for v in masks if np.any(v)]
names=[str(int(K[v][0]))for v in masks];masks.append(~vis);names.append('all')
def make_scores(X0,Y,a0,aT,last0,lastT,Q,Qv,film,eps,W):
    h0,dh0,e0,de0=a0;hT,dhT,eT,deT=aT
    b0,d0,B0,LB0,gd0=last0;bT,dT,BT,LBT,gdT=lastT
    D=h0-hT+Q[:,0];E=h0+hT-Q[:,1];S=e0-eT+D*E/2
    Dg=dh0-dhT+Qv[0];Eg=dh0+dhT-Qv[1];Sg=de0-deT+(Dg*E[:,None]+Eg*D[:,None])/2
    U=(B0+BT-Qv[2])/2
    Z=Dg[:,i0].real+D*U[:,i0].real
    z=(X0[:,i0]+Y[:,i0]).real/2;dz=(X0[:,i0]-Y[:,i0]).real/2
    v=(np.sum(abs(X0)**2,axis=1)-X0[:,i0].real**2+np.sum(abs(Y)**2,axis=1)-Y[:,i0].real**2)/2
    v1=(np.sum(abs(X0[:,K==9])**2,axis=1)+np.sum(abs(Y[:,K==9])**2,axis=1))/2
    P=np.c_[z*z,z**4,dz*dz,v,v1,z*z*v,z*z*v1,v*v]
    DP=np.c_[2*z,4*z**3,z*0,z*0,z*0,2*z*v,2*z*v1,z*0]
    Zp=P*Z[:,None]+D[:,None]*DP
    V=(X0+Y)/2;J=(X0-Y)/2
    # each hidden projector contributes four exact nulls: Dbar/symmetric v, Sbar/v, Ebar/antisymmetric w, Dbar*v times z? last from first.
    blocks=[]
    for mask in masks:
        vv=V*mask;jj=J*mask;m=int(mask.sum())
        uv=dot(vv,U);uj=dot(jj,U)
        zd=dot(vv,Dg)+D*(m+uv)
        zs=dot(vv,Sg)+S*(m+uv)
        ze=dot(jj,Eg)+E*uj
        blocks.append(np.c_[zd,zs,ze])
    # independent fixed camera Gaussian detector, actual noise. For pairs held, share eps.
    f=np.array(film)
    for key,sigma in [((1,0,0),.0007476619160650642),((1,1,0),.00043839161449976796),((1,2,0),.0002236587457687685)]:
        i=M.idx[key];j=N-1-i;f[...,i]+=np.sqrt(sigma)*eps[...,i];f[...,j]+=np.sqrt(sigma)*eps[...,j]
    A=W.poly(f,True)[:,0]
    return np.c_[S,Z,Zp,*blocks,A]
def run(seed=202612270615,n=768,h=.001,paired=False):
    t=time.time();rng=np.random.default_rng(seed);C=StrangChain(3,1.,h);Cfine=StrangChain(3,1.,h/2);W=FrozenMovie(C,.004);X,p=sample(rng,n)
    steps=round(.016/h);sub=round(.004/h);OUT=[]
    for row,X0 in enumerate(np.array_split(X,n//64)):
        a0=endscore(X0);last0=calc(X0);levels=2 if paired else 1;Ys=[X0.copy()for _ in range(levels)];last=[last0 for _ in range(levels)]
        Q=[np.zeros((len(X0),2))for _ in range(levels)];Qv=[np.zeros((3,*X0.shape),complex)for _ in range(levels)];movies=[[X0.copy()]for _ in range(levels)]
        def step(j,chain,noise):
            old=Ys[j];new=chain.solve(chain.mean_passive(old)+chain.c*noise,tol=1e-12);now=calc(new);b,d,B,LB,gd=last[j];bn,dn,Bn,LBn,gdn=now
            Q[j][:,0]+=dot((b+bn)/2,new-old);Q[j][:,1]+=(d+dn)*chain.h/2
            Qv[j][0]+=adj((new+old)/2,new-old)
            Qv[j][1]+=(gd+gdn)*chain.h/2;Qv[j][2]+=(LB+LBn)*chain.h/2
            Ys[j]=new;last[j]=now
        for k in range(steps):
            z1=realnoise(rng,len(X0),N)
            if paired:
                z2=realnoise(rng,len(X0),N);z=(Cfine.a*Cfine.c*z1+Cfine.c*z2)/C.c
                step(0,C,z);step(1,Cfine,z1);step(1,Cfine,z2)
            else:step(0,C,z1)
            if (k+1)%sub==0:
                for j in range(levels):movies[j].append(Ys[j].copy())
        eps=np.array([realnoise(rng,len(X0),N)for _ in range(5)])
        OUT.append(np.stack([make_scores(X0,Ys[j],a0,endscore(Ys[j]),last0,last[j],Q[j],Qv[j],movies[j],eps,W)for j in range(levels)]))
        if row%4==3:print('batches',row+1,n//64,time.time()-t,flush=True)
    R=np.concatenate(OUT,axis=1);k=n//3
    # fixed train, no detector witness in fitting. Collinear 'all' is retained; rank revealing solve.
    idx0=[1];idxscalar=list(range(1,10));idxd=idxscalar+[10+3*i for i in range(len(masks))];idxds=idxd+[11+3*i for i in range(len(masks))];idxall=idxds+[12+3*i for i in range(len(masks))]
    configs=[('constant',idx0),('scalar',idxscalar),('shell_D',idxd),('shell_D_S',idxds),('shell_D_S_E',idxall)]
    results=[];coefs=[]
    for name,idx in configs:
        tr=R[0,:k];z=tr[:,idx];scale=np.sqrt(np.mean(z*z,axis=0));coef,_,rank,_=lstsq(z/scale,-tr[:,0],cond=1e-8);coef/=scale;coefs.append((idx,coef))
        lev=[]
        for l in range(levels):
            a=R[l,k:];raw=a[:,0];Z=a[:,idx]@coef;S=raw+Z;A=a[:,-1];prod=S*A;nprod=Z*A
            lev.append(dict(raw_RMS=float(np.mean(raw*raw)**.5),adjusted_RMS=float(np.mean(S*S)**.5),raw_witness_SE=sd(raw*A)/np.sqrt(len(A)),adjusted_witness=float(np.mean(prod)),adjusted_witness_SE=sd(prod)/np.sqrt(len(A)),null_witness=float(np.mean(nprod)),null_witness_SE=sd(nprod)/np.sqrt(len(A))))
        if paired:
            a=R[:,k:];S=a[:,:,0]+np.einsum('lbi,i->lb',a[:,:,idx],coef);D=S[1]-S[0];dprod=S[1]*a[1,:,-1]-S[0]*a[0,:,-1];delta=dict(RMS=float(np.mean(D*D)**.5),cov=float(np.mean(dprod)),cov_SE=sd(dprod)/np.sqrt(len(D)))
        else:delta=None
        results.append(dict(name=name,rank=int(rank),indices=idx,coeff=coef.tolist(),levels=lev,paired=delta))
    out=dict(scope='actual original R3 passive Gibbs starting law, numerical passive movies and exact continuum latent nulls, no physical camera coefficient',seed=seed,n=n,train=k,held=n-k,h=[h,h/2]if paired else [h],T=.016,frame=.004,proposals=p,hidden_shells=names,ranks=[int(m.sum())for m in masks],results=results,elapsed=time.time()-t)
    tag='paired' if paired else 'single';(here/f'hidden_mode_vector_movie_{tag}.json').write_text(json.dumps(out,indent=2)+'\n')
    np.savez_compressed(here/f'hidden_mode_vector_movie_{seed}.npz',rows=R)
    print(json.dumps({**out,'results':[{k:v for k,v in d.items()if k not in ('indices','coeff')}for d in results]},indent=2),flush=True)
if __name__=='__main__':run()
