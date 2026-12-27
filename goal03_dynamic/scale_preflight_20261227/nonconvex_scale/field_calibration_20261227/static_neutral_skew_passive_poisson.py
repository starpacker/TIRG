"""True passive nonlinear residual controls on existing unordered static snapshots.
Training only minimizes passive residual squared, not direction signal; no new acquisition.
"""
from static_neutral_skew_second_control import *
def decompose(M,X,B):
    F,KF=M.field(np.stack([X,M.K*X]))
    sq,ab=M.modes(np.stack([F*F,F*KF]))
    active=M.g*(ab-.5*M.K*sq)
    return B-active,active

def passive_jac(M,X,V):
    F,FV=M.field(np.stack([X,V]))
    return -(M.K+float(M.rs[0]))*V-M.u/2*M.modes(F*F*FV)
def passive_parts(M,X,B,P,cam):
    # rP contains passive nonlinear drift only. Apply both true L and Lpass.
    ps=CAM[cam];ids=[M.idx[p]for p in ps];rates=M.K[ids]+M.m[0]
    z=X[:,ids]/S;pp=P[:,ids]/S;bb=B[:,ids]/S;dp=pp+z*rates
    x=to_real(z);b=to_real(bb);p=to_real(pp);dr=to_real(dp)
    Lp=(passive_jac(M,X,P)[:,ids]-M.u*M.N*X[:,ids]+rates*P[:,ids])/S
    Lt=(passive_jac(M,X,B)[:,ids]-M.u*M.N*X[:,ids]+rates*B[:,ids])/S
    F=M.field(X);sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
    J=np.zeros((len(X),6,6))
    for j,mode in enumerate(ps):
        def jpass(q):
            diff=M.keys-np.array(q);inds=np.array([M.idx.get(tuple(v),-1)for v in diff]);cc=np.zeros_like(X)
            ok=inds>=0;cc[:,ok]=X[:,inds[ok]]
            return jac_col(M,X,sq,q)+18*M.g*cc*(diff@np.array(q))
        Jp=jpass(mode);Jm=jpass(tuple(-v for v in mode))
        J[:,:,2*j]=to_real((Jp[:,ids]+Jm[:,ids])*(S[j]/S))
        J[:,:,2*j+1]=to_real(1j*(Jp[:,ids]-Jm[:,ids])*(S[j]/S))
    J+=np.diag(np.repeat(rates,2))[None]
    return x,b,p,dr,to_real(Lp),to_real(Lt),J

def evaluate_passive(M,X,B,cam):
    P,A=decompose(M,X,B)
    x,b,p,dr,Lp,Lt,J=passive_parts(M,X,B,P,cam)
    rates=tuple(float(M.K[M.idx[q]]+M.m[0])for q in CAM[cam])
    orig=evaluate(M,X,B,cam);rp=evaluate(M,X,P,cam)
    res=[];ap=[];at=[]
    for k,fun in enumerate(basis(cam,rates)):
        y=np.stack([np.broadcast_to(v,(len(x),))for v in fun(*x.T)],axis=1)
        C=y[:,:6];Jc=y[:,6:42].reshape(len(x),6,6);lap=y[:,42:]
        LCp=np.einsum('nij,nj->ni',Jc,p)+lap
        LCt=np.einsum('nij,nj->ni',Jc,b)+lap
        cross=2*np.einsum('nij,nij,j->ni',Jc,J,np.repeat(D,2))
        q=(C*dr).reshape(len(x),3,2).sum(2)
        qp=(LCp*dr+C*Lp+cross).reshape(len(x),3,2).sum(2)
        qt=(LCt*dr+C*Lt+cross).reshape(len(x),3,2).sum(2)
        assert np.allclose(q.sum(1),rp[:,k,1],atol=1e-8,rtol=1e-9)
        res.append(q);ap.append(qp);at.append(qt)
    # [raw, total first control, Lpsi, E_f,E_g, passive first control,active first control, 3 group rP, 3 group Lpass rP, 3 group Ltot rP]
    return np.concatenate([orig,rp[...,1:2],orig[...,1:2]-rp[...,1:2],np.stack(res,1),np.stack(ap,1),np.stack(at,1)],axis=2)

def ck():
    M=FieldStrang(3,*PARAM[3],H).model;v=np.arange(M.N)-M.i0;X=(.001*np.cos(v)+.001j*np.sin(v))[None,:];B=drift(M,X);P,_=decompose(M,X,B)
    h=1e-4;cam='B'
    def rr(x):
        bt=drift(M,x);bp,_=decompose(M,x,bt)
        return evaluate(M,x,bp,cam)[...,1]
    R=rr(X);ll=np.zeros_like(R)
    for p in range(M.i0,M.N):
        Y=np.zeros_like(X)
        if p==M.i0:
            Y[:,p]=1.;ll+=(rr(X+h*Y)-2*R+rr(X-h*Y))/h**2
        else:
            for a in (1,1j):
                Y[:,p]=a/np.sqrt(2);Y[:,M.N-1-p]=a.conjugate()/np.sqrt(2)
                ll+=(rr(X+h*Y)-2*R+rr(X-h*Y))/h**2
    v=evaluate_passive(M,X,B,cam)
    errs=[]
    for V,cols in [(P,slice(10,13)),(B,slice(13,16))]:
        fd=ll+(rr(X+h*V)-rr(X-h*V))/(2*h)
        exact=v[...,cols].sum(-1);errs.append(float(np.max(abs(fd-exact))))
    assert max(errs)<.03,errs
    print('passive and total true full generator FD max',errs,flush=True)

def fit(train):
    # train (chain, camera, sample, pair, 16); flatten chain/sample preserving camera pair.
    V=train.transpose(0,2,1,3,4).reshape(-1,2,len(PAIRS),16)
    p=V[...,5];Z=V[...,10:13];z=Z.sum(-1)
    beta=(p*z).mean(0)/(z*z).mean(0)
    bet3=np.zeros((2,len(PAIRS),3))
    for i in range(2):
      for k in range(len(PAIRS)):
        mat=Z[:,i,k];s=np.sqrt(np.mean(mat*mat,axis=0));s=np.maximum(s,1e-20)
        # tiny fixed numerical ridge; fitting only true passive residual squared.
        zz=mat/s;bet3[i,k]=np.linalg.solve(zz.T@zz+1e-6*len(zz)*np.eye(3),zz.T@p[:,i,k])/s
    return [np.broadcast_to(beta[...,None],bet3.shape).copy(),bet3]
def audit(V,beta):
    # (chain, camera, sample, pair, 16)
    pp=V[...,5];aa=V[...,6];Zp=V[...,10:13];Zt=V[...,13:16];bc=beta[None,:,None,:,:]
    pv=pp-np.sum(Zp*bc,axis=-1)
    av=aa-np.sum((Zt-Zp)*bc,axis=-1)
    tot=pv+av
    assert np.allclose(tot,V[...,1]-np.sum(Zt*bc,axis=-1),rtol=1e-8,atol=1e-8)
    norm=np.sqrt(V[...,3].mean((0,2))*V[...,4].mean((0,2)))
    vals=np.stack([V[...,0],pp,aa,pv,av,tot],axis=-1)
    m=vals.mean(2);point=m.mean(0)/norm[...,None];se=m.std(0,ddof=1)/2/norm[...,None]
    rms=np.sqrt((vals**2).mean((0,2)))/norm[...,None]
    var=np.var(vals,axis=2,ddof=1).mean(0)/(norm[...,None]**2)
    return dict(point=point.tolist(),chain_SE=se.tolist(),rms=rms.tolist(),variance=var.tolist(),held_chain_means=m.tolist(),norm=norm.tolist())
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;roots=[];pins=[]
    for seed in SEEDS[R]:
      p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];lev=[]
      for l in range(2):
        ch=[]
        for c in range(N):
            X=snap[l,:,c,:];o=[]
            for j in range(0,len(X),8):
                Y=X[j:j+8];B=drift(M,Y);o.append([evaluate_passive(M,Y,B,cam)for cam in CAM])
            ch.append(np.concatenate(o,axis=1))
        lev.append(ch)
      roots.append(lev)
    Q=np.array(roots);out=[]
    for train in range(2):
        vals=[]
        for beta in fit(Q[train,1]):
            vals.append(dict(beta=beta.tolist(),coarse_fine=[audit(Q[1-train,lev],beta)for lev in range(2)]))
        out.append(dict(train=train,models=vals))
    for fold in out:
        for i,model in enumerate(fold['models']):
            f=model['coarse_fine'][1];p=np.array(f['point']);r=np.array(f['rms'])
            print(R,fold['train'],i,'A/B closure P/A,total point',np.round(p[:,[2,4,5],3:],5).tolist(),'passive rms/active rms',np.round(r[:,[2,4,5],3]/r[:,[2,4,5],4],3).tolist(),'passive rms reduction',np.round(r[:,[2,4,5],1]/r[:,[2,4,5],3],3).tolist(),flush=True)
    (HERE/f'R{R}_static_neutral_skew_passive_poisson.json').write_text(json.dumps(dict(R=R,scope='original approved unordered finite-step static snapshots, no new acquisition; training minimizes only passive equation residual on other root, true generator controls',raw_sha256=pins,columns=['raw','passive1','active1','passive2','active2','total2'],results=out),indent=2)+'\n')
if __name__=='__main__':
    ck()
    for R in PARAM:main(R)
