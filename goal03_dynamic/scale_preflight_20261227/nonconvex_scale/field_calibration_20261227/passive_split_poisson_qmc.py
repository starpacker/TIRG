"""Nonperturbative-u passive Poisson trials via known-density Sobol integration.
No trajectories, no time arrow sampling. Real active old snapshots used only to audit residuals."""
from static_neutral_skew_shell_poisson import *
from passive_gibbs_qmc_preflight import proposal,ROOTS,logsumexp
from functools import lru_cache
@lru_cache(None)
def lowfun(cam):
    x=sy.symbols('x:6',real=True);z=[x[2*i]+sy.I*x[2*i+1]for i in range(3)]
    n=CLOSURE[cam];k=abs(n);c=sy.expand(sy.re(sy.prod((z[i] if n[i]>0 else sy.conjugate(z[i]))**int(k[i]) for i in range(3))))
    rad=[x[2*i]**2+x[2*i+1]**2 for i in range(3)]
    vals=[c]+[c*r for r in rad]+[c*rad[i]*rad[j]for i in range(3)for j in range(i,3)]
    out=[]
    for f in vals:
        g=[sy.diff(f,v)for v in x];lap=sum(float(D[i//2])*sy.diff(f,v,2)for i,v in enumerate(x))
        out.append(sy.lambdify(x,[f]+g+[lap],modules='numpy',cse=True))
    return out

def active_rows(M,X,B,P,cam,cuts):
    ids=[M.idx[x]for x in CAM[cam]];ps=np.array(CAM[cam]);last=None;rows=[]
    for cut in cuts:
        mask=M.K<=cut;Xs=X*mask
        F,KF,FP,KFP,FB,KFB=M.field(np.stack([Xs,Xs*M.K,P*mask,P*mask*M.K,B*mask,B*mask*M.K]))
        sq,ab,sp,ap,sb,ab0=M.modes(np.stack([F*F,F*KF,F*FP,FP*KF+F*KFP,F*FB,FB*KF+F*KFB]))
        dr=to_real(M.g*(ab[:,ids]-.5*M.K[ids]*sq[:,ids])/S)
        lp=to_real(M.g*(ap[:,ids]-M.K[ids]*sp[:,ids])/S)
        lt=to_real(M.g*(ab0[:,ids]-M.K[ids]*sb[:,ids])/S)
        J=np.zeros((len(X),6,6))
        for j,q in enumerate(ps):
            def v(q):
                ds=ps-q;ix=np.array([M.idx.get(tuple(a),-1)for a in ds]);cc=np.zeros((len(X),3),complex);ok=ix>=0;cc[:,ok]=Xs[:,ix[ok]]
                return M.g*(9*np.dot(q,q)+9*np.sum(ds*ds,axis=1)-M.K[ids])*cc
            a1=v(q);a2=v(-q)
            J[:,:,2*j]=to_real((a1+a2)*(S[j]/S));J[:,:,2*j+1]=to_real(1j*(a1-a2)*(S[j]/S))
        cur=(dr,lp,lt,J)
        rows.append(cur if last is None else tuple(a-b for a,b in zip(cur,last)));last=cur
    return rows

def eval_basis(M,X,B,P,cam):
    x,b,p,pr,cuts=shell_parts(M,X,B,P,cam);ar=active_rows(M,X,B,P,cam,cuts)
    rates=tuple(float(M.K[M.idx[q]]+M.m[0])for q in CAM[cam]);orig=evaluate(M,X,B,cam);rp=evaluate(M,X,P,cam)
    # passive row sum and active row sum checked against true force decomposition.
    assert np.allclose(sum(q[0]for q in ar),b-p,atol=1e-8)
    xrad=(x*x).sum(1);gR=2*x;LRp=(gR*p).sum(1)+4*D.sum();LRt=(gR*b).sum(1)+4*D.sum()
    lf=[];lp=[];lt=[]
    for fun in lowfun(cam):
        v=np.stack([np.broadcast_to(q,(len(X),))for q in fun(*x.T)],axis=1)
        lf.append(v[:,0]);lp.append(np.sum(v[:,1:7]*p,axis=1)+v[:,7]);lt.append(np.sum(v[:,1:7]*b,axis=1)+v[:,7])
    lf=np.stack(lf,1);lp=np.stack(lp,1);lt=np.stack(lt,1)
    # Exact derivative along uniform field: passive cubic derivative is -u/2 Fourier(φ_s²);
    # quadratic gradient-square activity is independent of uniform mode. 
    ids=[M.idx[q]for q in CAM[cam]];last=None;Pzero=[np.zeros_like(x)]
    for cut in cuts:
        F=M.field(X*(M.K<=cut));sq=M.modes(F*F)
        v=to_real(-M.u/2*sq[:,ids]/S)
        Pzero.append(v if last is None else v-last);last=v
    z0=X[:,M.i0].real;zP=P[:,M.i0].real;zT=B[:,M.i0].real
    lp_odd=lp*z0[:,None]+lf*zP[:,None];lt_odd=lt*z0[:,None]+lf*zT[:,None]
    outputs=[]
    for pair,fun in enumerate(basis(cam,rates)):
      y=np.stack([np.broadcast_to(v,(len(X),))for v in fun(*x.T)],axis=1)
      C=y[:,:6];JC=y[:,6:42].reshape(len(x),6,6);lap=y[:,42:]
      LCp=np.einsum('nij,nj->ni',JC,p)+lap;LCt=np.einsum('nij,nj->ni',JC,b)+lap
      def derive(rows):
        rv=[];pp=[];tt=[];ppR=[];ttR=[]
        for dr,Lp,Lt,J in rows:
            cross=2*np.einsum('nij,nij,j->ni',JC,J,np.repeat(D,2))
            q=(C*dr).reshape(len(X),3,2).sum(2)
            qp=(LCp*dr+C*Lp+cross).reshape(len(X),3,2).sum(2)
            qt=(LCt*dr+C*Lt+cross).reshape(len(X),3,2).sum(2)
            gq=(JC*dr[:,:,None]+C[:,:,None]*J).reshape(len(X),3,2,6).sum(2)
            cr=2*np.einsum('nij,nj,j->ni',gq,gR,np.repeat(D,2))
            ppR.append(qp*xrad[:,None]+q*LRp[:,None]+cr);ttR.append(qt*xrad[:,None]+q*LRt[:,None]+cr)
            rv.append(q);pp.append(qp);tt.append(qt)
        return [np.concatenate(v,1)for v in (rv,pp,tt,ppR,ttR)]
      pp,p1,t1,pR,tR=derive(pr);aa,a1,at,aR,atR=derive(ar)
      # rV includes H through actual generator acting on high corrections, not through the initial f/c.
      assert np.allclose(pp.sum(1),rp[:,pair,1],atol=1e-8)
      assert np.allclose(aa.sum(1),orig[:,pair,1]-rp[:,pair,1],atol=1e-8)
      # ψ0 correction: passive shell basis and low products. ψ1: active shell basis + odd zero-mode low products.
      Lp0=np.c_[p1,pR,lp];Lt0=np.c_[t1,tR,lt]
      Lp1=np.c_[a1,aR,lp_odd];Lt1=np.c_[at,atR,lt_odd]
      h0=np.concatenate([(C*v).reshape(len(X),3,2).sum(2)for v in Pzero],axis=1)
      h0=np.c_[h0,h0*xrad[:,None],np.zeros_like(lf)]*PARAM[M.R][1]
      h1=np.c_[np.zeros_like(a1),np.zeros_like(aR),lf]*PARAM[M.R][1]
      outputs.append((rp[:,pair,1],orig[:,pair,1]-rp[:,pair,1],Lp0,Lt0,Lp1,Lt1,h0,h1))
    return tuple(np.stack([v[j]for v in outputs],axis=1)for j in range(8))

def gather(M,X,Bactual):
    out=[]
    for j in range(0,len(X),10):
        Y=X[j:j+10];base=drift(M,Y);P,_=decompose(M,Y,base);B=base if Bactual is None else Bactual[j:j+10]
        if Bactual is None:
            # actual active V path includes fixed physical g and calibrated H, while passive QMC density stays even.
            B=B.copy();B[:,M.i0]+=PARAM[M.R][1]
        oo=[eval_basis(M,Y,B,P,cam)for cam in CAM]
        out.append([np.stack([q[i]for q in oo])for i in range(8)])
    return [np.concatenate([q[i]for q in out],axis=1)for i in range(8)]

def ls(X,y,w):
    s=np.maximum(np.sqrt(np.einsum('n,ni->i',w,X*X)),1e-20);Z=X/s
    # standardized fixed regularization; no time-arrow acquisition/training
    return np.linalg.solve(Z.T@(w[:,None]*Z)+1e-4*np.eye(len(s)),Z.T@(w*y))/s
def fit_split(data,w):
    pp,aa,Lp,Lt,P1,T1,H0,H1=data;n0=Lp.shape[-1];nr=(n0-10)//2;n1=P1.shape[-1];na=(n1-10)//2
    I=np.r_[np.arange(nr),np.arange(n0-10,n0)];J=np.r_[np.arange(na),np.arange(n1-10,n1)]
    b=np.zeros((2,len(PAIRS),n0));cg=np.zeros((2,len(PAIRS),n1));ch=np.zeros_like(cg);bc=np.zeros_like(b)
    for cam in range(2):
      for k in range(len(PAIRS)):
        b[cam,k,I]=ls(Lp[cam,:,k][:,I],pp[cam,:,k],w)
        rg=aa[cam,:,k]-(Lt-Lp-H0)[cam,:,k]@b[cam,k]
        rh=-H0[cam,:,k]@b[cam,k]
        cg[cam,k,J]=ls(P1[cam,:,k][:,J],rg,w)
        ch[cam,k,J]=ls(P1[cam,:,k][:,J],rh,w)
        second=-(T1-P1-H1)[cam,:,k]@(cg[cam,k]+ch[cam,k])-H1[cam,:,k]@cg[cam,k]
        bc[cam,k,I]=ls(Lp[cam,:,k][:,I],second,w)
    return b,cg,ch,bc
def audit_split(data,w,b,cg,ch,bc):
    pp,aa,Lp,Lt,P1,T1,H0,H1=data
    mul=lambda a,b:np.einsum('cnki,cki->cnk',a,b)
    ep=pp-mul(Lp,b);rg=aa-mul(Lt-Lp-H0,b);rh=-mul(H0,b)
    rgc=rg-mul(P1,cg);rhc=rh-mul(P1,ch)
    gg=-mul(T1-P1-H1,cg);gh=-mul(T1-P1-H1,ch)-mul(H1,cg);hh=-mul(H1,ch)
    second=gg+gh;controlled=second-mul(Lp,bc)
    # full finite active identity retains pure H², as active measure is not passive.
    total=ep+rgc+rhc+gg+gh+hh
    v=np.stack([pp,ep,rg,rh,rgc,rhc,gg,gh,hh,second,controlled,total],axis=-1)
    return dict(mean=np.einsum('n,cnki->cki',w,v).tolist(),rms=np.sqrt(np.einsum('n,cnki->cki',w,v*v)).tolist())
def main(R):
    M=FieldStrang(R,PARAM[R][0],0.,H).model;A=FieldStrang(R,*PARAM[R],H).model;panels=[]
    for root in ROOTS:
        X,lw,m=proposal(M,9,root);w=np.exp(lw-logsumexp(lw));data=gather(M,X,None);panels.append((data,w))
    actual=[];pins=[]
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rc=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rc['sha256'];pins.append(rc['sha256']);snap=np.load(p)['snapshots']
        Y=np.concatenate([snap[1,::3,c,:]for c in range(N)]);B=np.concatenate([drift(A,Y[j:j+10])for j in range(0,len(Y),10)]);actual.append(gather(M,Y,B))
    out=[]
    for held in range(2):
        train,w=panels[1-held];d,w2=panels[held];a=actual[held];wa=np.ones(a[0].shape[1])/a[0].shape[1]
        b,cg,ch,bc=fit_split(train,w);p=audit_split(d,w2,b,cg,ch,bc);ac=audit_split(a,wa,b,cg,ch,bc)
        out.append(dict(held=held,passive_ESS=float(1/(w2@w2)),b=b.tolist(),cg=cg.tolist(),ch=ch.tolist(),bc=bc.tolist(),passive_held=p,actual_old_held=ac))
        m=np.array(p['mean']);z=np.array(ac['mean'])
        print(R,held,'A pure g², gH, H², controlled',[m[0,[2,4,5],i].tolist()for i in (6,7,8,10)],'B controlled first',m[1,[2,4,5],4].tolist(),'actual full',z[:,[2,4,5],11].tolist(),flush=True)
    (HERE/f'R{R}_passive_split_poisson_qmc.json').write_text(json.dumps(dict(R=R,scope='known passive Gibbs quadrature and exact split between activity and conservative uniform field; 512 Sobol integration nodes, no physical acquisitions; old actual unordered fine stride3 diagnostics; finite residual unclosed',raw_sha256=pins,columns=['passive_initial','passive_residual','active_r','field_r','active_r_controlled','field_r_controlled','g2','gH','H2','mixed_without_H2','mixed_controlled','actual_total'],roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
