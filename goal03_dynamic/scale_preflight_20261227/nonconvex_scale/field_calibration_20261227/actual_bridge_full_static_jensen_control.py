"""Reference OU shell-rate fitting on opposite old static root; exact conditional Jensen energy.
Mathematical bridge only, no new physical experiment."""
from actual_full_movie_bridge_preburn import *
class GeneralMom(Moments):
    def __init__(self,M,G,mu,H0,ar):
        super().__init__(M,G,mu,H0);self.ar=ar
    def evaluate(self,z,v,coef):
        M=self.M;A,B,C,A2,bc2,bc1,s3=coef;sv=float(v.sum());ar=self.ar
        mean=drift(M,z)+ar*z-self.u*sv/2*z;mean[:,M.i0]+=self.H0-ar[M.i0]*self.mu+self.g*(M.K@v)
        F=M.field(z);z2=fftn(F*F,axes=(-3,-2,-1))/M.P**3;z2=z2.reshape(len(z),-1);zgrid=np.zeros_like(z2);zgrid[:,np.ravel_multi_index(self.gridids,(M.P,)*3)]=z
        K=-self.u/2*z2;K[:,0]=0
        linear=(abs(K)**2)@A+(abs(zgrid)**2)@B-2*((K*zgrid.conj()).real)@C
        diag=ar[None]-M.K[None]-self.r-self.u*(sv+np.sum(abs(z)**2,1)[:,None])/2
        linear+=np.sum(v[None]*diag**2,1)
        quad=2*(self.u**2/4*(abs(z)**2)@A2+bc2-self.u*bc1*z[:,M.i0].real);cubic=self.u**2/6*s3
        return mean,np.sum(abs(mean)**2,1)+linear+quad+cubic
def fit_ref(M,X,H0):
    mu=float(X[:,M.i0].real.mean());Y=X.copy();Y[:,M.i0]-=mu;v=np.mean(abs(Y)**2,0);bb=[]
    for i in range(0,len(X),8):
        b=drift(M,X[i:i+8]);b[:,M.i0]+=H0;bb.append(b)
    B=np.concatenate(bb);vx=np.mean((Y.conj()*B).real,0)
    ar=np.zeros(M.N);old_shell=[]
    for K in np.unique(M.K):
        sel=M.K==K;var=float(v[sel].mean());rate=float(-vx[sel].mean()/var);# stable rate from variance and drift regression, no arrow
        # actual stationarity for orthonormal real modes yields 1/var. Blend to reduce finite root uncertainty.
        a=max(.5,.5*rate+.5/var);ar[sel]=a;old_shell.append([float(K),var,rate,a])
    return ar,mu,old_shell
def run(R,cam,nnode=1,pretime=.04):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m0,mu0=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m0
    ids=np.array([G.idx[p]for p in CAM[cam]]);neg=G.N-1-ids;a0=np.repeat(G.K[ids]+m0,2);yn,logq,logpeak=math_nodes(a0,8,202612290101+R);yn=yn[:nnode];logq=logq[:nnode]
    xs=[];tr=[];pins=[]
    for seed in SEEDS[R]:
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];snap=np.load(path)['snapshots'];pins.append(rec['sha256']);xs.append(np.concatenate([snap[1,[0,snap.shape[1]//2,snap.shape[1]-1],c,:]for c in range(N)]));tr.append(np.concatenate([snap[1,::4,c,:]for c in range(N)]))
    out=[]
    for held,X in enumerate(tr):
        ar,mu,shell=fit_ref(M,tr[1-held],H0);obj=GeneralMom(M,G,mu,H0,ar);a=np.repeat(ar[ids],2);Xn=to_real(X[:,ids]/S);N0=len(X);q,w=leggauss(6);cache=[]
        for j in range(-1,4):
            lo=0. if j==-1 else pretime+j*GAP;gap=pretime if j==-1 else GAP
            for t,wt in zip(lo+gap*(q+1)/2,w*gap/2):
                e,K,v,Et=cond_pre(a,t,pretime);vr=1/ar*(-np.expm1(-2*ar*t));vr[ids]=v[0::2]*(2*S*S);vr[neg]=vr[ids];cf=obj.coeff(vr);cache.append((j,t,wt,e,K,v,Et,vr,cf))
        rows=[]
        for plus in (True,False):
            y=yn if plus else yn[:,::-1];U,_,end,_=sequences(y,a);lp0=evalg(prop(end,pretime,a),Xn)[0];J=np.zeros((nnode,N0));energy=np.zeros_like(J);mixed=np.zeros_like(J)
            for j,t,wt,e,K,v,Et,vr,cf in cache:
                f=prop(end,pretime-t,a) if j==-1 else prop(U[j],pretime+(j+1)*GAP-t,a);_,Af,muf=f
                B=y[:,None,:,:]-Xn[None,:,None,:]*e.T[None,None];mn=Et[None,None]*Xn[None]+np.einsum('if,nkfi->nki',K,B)
                mean=np.broadcast_to(X[None],(nnode,N0,G.N)).copy();mean[:,:,G.i0]-=mu;mean*=np.exp(-ar*t);mean[:,:,G.i0]+=mu;mean[:,:,ids]=(mn[:,:,0::2]+1j*mn[:,:,1::2])*S;mean[:,:,neg]=mean[:,:,ids].conj()
                zm=mean.reshape(-1,G.N);em=[];sq=[]
                for i in range(0,len(zm),6):
                    rr,ss=obj.evaluate(zm[i:i+6],vr,cf);em.append(rr);sq.append(ss)
                mm=np.concatenate(em).reshape(nnode,N0,G.N);ss=np.concatenate(sq).reshape(nnode,N0);mn_d=to_real(mm[:,:,ids].reshape(-1,3)/S).reshape(nnode,N0,6)
                trace=2*(ar[ids]-G.K[ids]-float(M.rs[0]))[None,None,:]-M.u*(np.sum(abs(mean)**2,2)+vr.sum())[:,:,None]
                mix=-np.sum(mn_d*Af[:,None]*(mn-muf[:,None]),2)-np.sum(Af[:,None,0::2]*v[None,None,0::2]*trace,2)
                energy+=wt*ss/4;mixed+=wt*mix;J+=wt*(mix-ss/4)
            ratio=(lp0*np.exp(J)).mean(1)/np.exp(logq-logpeak);res=dict(direction='F'if plus else 'R',median_J=float(np.median(J)),median_energy=float(np.median(energy)),median_mixed=float(np.median(mixed)),ratios=ratio.tolist(),median_ratio=float(np.median(ratio)),p0_normalized=(lp0/np.exp(logq-logpeak)[:,None]).tolist(),J=J.tolist())
            print(R,held,'mu',mu,'rates',ar[ids],{k:v for k,v in res.items() if k not in ('p0_normalized','J')},flush=True);rows.append(res)
        out.append(dict(held=held,mu=mu,shells=shell,results=rows))
    (HERE/f'R{R}_{cam}_actual_bridge_full_static_jensen_control.json').write_text(json.dumps(dict(R=R,H=H0,cam=cam,scope='other approved old static root fits OU reference only; true actual Gaussian bridge Jensen, no physical acquisition',roots=out),indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
