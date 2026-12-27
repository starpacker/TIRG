"""Bounded Gaussian envelope camera witnesses, current-optimized dual residuals.
No new acquisitions, prior fixed gap only, static moment diagnostics.
"""
from static_finite_gap_primal_dual import *
from static_active_triad_hodge import HERE
from math import comb
QG=.2;T=.004;nodes,ww=leggauss(24);TS=T*(nodes+1)/2;WW=ww*T/2
def rmax(k,g):return 1. if k==0 else (k/(2*g*np.e))**(k/2)
@lru_cache(None)
def fpack(cam,rates):
    x=sy.symbols('x:6',real=True);z=[x[2*i]+sy.I*x[2*i+1]for i in range(3)]
    nr=sy.exp(-QG*sum(v*v for v in x));n=CLOSURE[cam];k=abs(n)
    g=sy.expand(sy.re(sy.prod((z[i] if n[i]>0 else sy.conjugate(z[i]))**int(k[i])for i in range(3))))
    a=np.r_[2*np.array(rates),np.dot(k,rates)];p=[x[2*i]**2+x[2*i+1]**2-2*float(D[i])/rates[i]for i in range(3)]+[g]
    out=[]
    for i,f0 in enumerate(p):
        f=f0*nr;C=[sy.diff(f,v)for v in x];J=[[sy.diff(c,v)for v in x]for c in C]
        lap=sum(float(D[j//2])*sy.diff(f,v,2)for j,v in enumerate(x))
        qp=lap+a[i]*f;qgrad=[sy.diff(qp,v)for v in x];qlap=sum(float(D[j//2])*sy.diff(qp,v,2)for j,v in enumerate(x))
        lapC=[sy.diff(lap,v)for v in x]
        B=rmax(2,QG)+2*D[i]/rates[i] if i<3 else rmax(int(k.sum()),QG)
        out.append((sy.lambdify(x,[f]+C+sum(J,[])+lapC+[qp]+qgrad+[qlap],modules='numpy',cse=True),float(a[i]),float(B)))
    return out
def gather(M,X,B,cam):
    x,b,dr,Ldr,J=parts(M,X,B,cam);Z,JD=full_gradient(M,X,cam)
    rates=tuple(float(M.K[M.idx[p]]+M.m[0])for p in CAM[cam]);rr=np.repeat(rates,2)
    Lb=Ldr-b*rr;Jb=J-np.diag(rr)[None];Jfull=JD-rr[None,:,None]*Z[None,:,:]
    data=[];gr=[];params=[]
    for fun,a,bb in fpack(cam,rates):
        y=np.stack([np.broadcast_to(v,(len(X),))for v in fun(*x.T)],axis=1)
        f=y[:,0];C=y[:,1:7];JC=y[:,7:43].reshape(len(X),6,6);lapC=y[:,43:49];q=y[:,49];qgrad=y[:,50:56];qlap=y[:,56]
        LC=np.einsum('nij,nj->ni',JC,b)+lapC
        r=np.einsum('ni,ni->n',C,b)+q;Lf=r-a*f
        Lr=np.einsum('ni,ni->n',LC,b)+np.einsum('ni,ni->n',C,Lb)+2*np.einsum('nij,nij,j->n',JC,Jb,np.repeat(D,2))+qgrad.__mul__(b).sum(1)+qlap
        gf=C@Z;grr=np.einsum('ni,nij->nj',C,Jfull)+(np.einsum('ni,nij->nj',b,JC)+qgrad)@Z
        data.append(np.stack([f,r,Lf,Lr],axis=1));gr.append(np.stack([gf,grr],axis=1));params.append([a,bb])
    d=np.stack(data,axis=1);g=np.stack(gr,axis=1)
    return d,g,np.array(params)
def compute(M,X,B,cam):
    d,g,par=gather(M,X,B,cam)
    f,r,Lf,Lr=[d[...,i]for i in range(4)];a,bb=par.T
    e=np.exp(-TS[:,None]*a);k=-np.expm1(-TS[:,None]*a)/a
    delta=(e[:,None,:]-1)*f[None]+k[:,None,:]*r[None]
    z=np.tanh(delta/bb);s=1-z*z
    u=f[None]+bb[None,None,:]*z
    dt=s*e[:,None,:]*(-a*f+r)[None]
    coef0=1+s*(e[:,None,:]-1);coef1=s*k[:,None,:]
    # gradient energy of delta and u in full field
    G=np.einsum('nfik,nfjk->nfij',g,g);deltaC=np.broadcast_to(np.stack([e-1,k],axis=-1)[:,None,:,:],(*delta.shape,2))
    GC=np.stack([coef0,coef1],axis=-1)
    de=np.einsum('tnfi,nfij,tnfj->tnf',deltaC,G,deltaC)
    Lu=Lf[None]+s*((e[:,None,:]-1)*Lf[None]+k[:,None,:]*Lr[None])-(2/bb)[None,None,:]*s*z*de
    energy=np.einsum('tnfi,nfij,tnfj->tnf',GC,G,GC)
    ru=dt-Lu;av=dt+Lu
    moments=np.stack([ru*ru,av*av,av*ru,energy],axis=-1).transpose(1,0,2,3)
    xcross=np.einsum('nfik,njk->nfij',g[:,:3],g[:,3,0]) if False else np.einsum('nfik,njk->nfij',g[:,:3],g[:,3])
    # trial static skew and exact zero mean controls
    Uf=u[::-1,:,:3];Uc=u[:,:,3,None];LF=Lu[::-1,:,:3];LC=Lu[:,:,3,None]
    sr=Uf*LC-LF*Uc
    cross=np.einsum('tnfi,nfij,tnj->tnf',GC[::-1,:,:3],xcross,GC[:,:,3])
    zprod=Uf*LC+LF*Uc+2*cross
    raw=np.einsum('t,tnf->nf',WW,sr)
    controls=[zprod.transpose(1,2,0)]
    for i,j in [(0,0),(0,1),(1,0),(1,1)]:
        c=d[:,:3,i]*d[:,3,2+j,None]+d[:,:3,2+i]*d[:,3,j,None]+2*xcross[:,:,i,j]
        controls.append(c[...,None])
    controls.extend([Lf[:,:3,None],np.broadcast_to(Lf[:,3,None,None],(len(X),3,1)),Lr[:,:3,None],np.broadcast_to(Lr[:,3,None,None],(len(X),3,1))])
    return raw,np.concatenate(controls,axis=2),moments,bb
def fit(raw,z):
    # root shape chain,cam,sample,pair,(control)
    d=z.shape[-1];out=np.zeros((2,3,d))
    for i in range(2):
      for k in range(3):
        X=z[:,i,:,k].reshape(-1,d);y=raw[:,i,:,k].reshape(-1);X=X-X.mean(0);y=y-y.mean();s=np.maximum(np.sqrt(np.mean(X*X,axis=0)),1e-20);Z=X/s
        out[i,k]=np.linalg.solve(Z.T@Z+1e-3*len(Z)*np.eye(d),Z.T@y)/s
    return out
def audit(root,beta,Jup):
    raw,z,mo,bb=root
    # mo (chain,cam,sample,time,feat,4)
    control=raw-np.einsum('acspd,cpd->acsp',z,beta);mu=control.mean(2);vals=[]
    for cam in range(2):
        Q=mo[:,cam].mean((0,1));r,a,ar,en=[Q[...,j]for j in range(4)]
        # osc(u)/2 <= 2*B because bounded original f plus B*tanh correction.
        Btot=2*bb[cam]
        out=[]
        for i in range(3):
            j=3;res=[]
            for m in (.25,.5,1.,2.,4.):
                lam=m/T
                # q(theta) = p(1-theta)^2+q theta²+2r theta(1-theta)
                p=a/lam+4*en;q=r/lam+4*(Btot[None,:]**2)*Jup**2;cross=ar/lam
                theta=np.clip((p-cross)/np.maximum(p+q-2*cross,1e-30),0,1)
                new=np.maximum(0,p*(1-theta)**2+q*theta**2+2*cross*theta*(1-theta))
                df=np.sqrt(np.einsum('t,tf->f',WW*np.exp(2*lam*(T-TS)),r/lam))
                dv0=np.sqrt(np.einsum('t,tf->f',WW*np.exp(-2*lam*TS),p));dv1=np.sqrt(np.einsum('t,tf->f',WW*np.exp(-2*lam*TS),new))
                old=df[i]*dv0[j]+df[j]*dv0[i];newb=df[i]*dv1[j]+df[j]*dv1[i]
                res.append([m,float(old),float(newb),float(theta[:,i].mean()),float(theta[:,j].mean())])
            old=min(x[1]for x in res);new=min(x[2]for x in res);v=mu[:,cam,i].mean();se=mu[:,cam,i].std(ddof=1)/2
            out.append(dict(point=float(v),SE=float(se),old=old,new=new,nominal_separate=bool(abs(v)>new),ratio=float(new/old),candidates=res))
        vals.append(out)
    return dict(results=vals,variance_ratio_raw_control=(raw.var(2,ddof=1).mean(0)/control.var(2,ddof=1).mean(0)).tolist())
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;tri=json.loads((HERE/f'R{R}_static_active_triad_hodge.json').read_text())['roots'];roots=[];pins=[]
    for held,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];lev=[]
        for l in range(2):
          ch=[]
          for c in range(N):
            X=snap[l,:,c,:];o=[]
            for k in range(0,len(X),10):
                Y=X[k:k+10];B=drift(M,Y);o.append([compute(M,Y,B,cam)for cam in CAM])
            rows=[np.concatenate([np.stack([q[i]for q in batch])for batch in o],axis=1)for i in range(3)]
            ch.append(rows)
          lev.append([np.stack([x[i]for x in ch])for i in range(3)]+[np.stack([q[3]for q in o[0]])])
        roots.append(lev)
    out=[]
    for held in range(2):
        b=fit(*roots[1-held][1][:2]);v=[]
        for l in range(2):
            Jup=np.sqrt(np.mean(np.array(tri[held]['coarse_fine_chain_norm2'][l])[:,2]));v.append(audit(roots[held][l],b,Jup))
        out.append(dict(held=held,coarse_fine=v))
        print(R,held,'B bounded fixed gap point / err old,new',[(q['point'],q['old'],q['new'])for q in v[1]['results'][1]],flush=True)
    (HERE/f'R{R}_static_bounded_current_movie_trial.json').write_text(json.dumps(dict(R=R,scope='original fixed-gap bounded Gaussian envelope witness trial; old unordered finite-step snapshots only; no population cert',raw_sha256=pins,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
