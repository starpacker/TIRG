"""Conditional Gaussian bridge Jensen lower for actual full-movie likelihood.
Exact conditional Gaussian drift moments (Wick decomposition); math film nodes only, no physical acquisition."""
from actual_full_movie_gaussian_trial import *
from scipy.fft import fftn,ifftn
from field_strang_validation import realnoise

class Moments:
    def __init__(self,M,G,mu,H0):
        self.M=M;self.G=G;self.mu=mu;self.H0=H0;self.mp=float(G.m[0]);self.r=float(M.rs[0]);self.u=M.u;self.g=M.g
        # differences p-q up to 2R
        df=M.keys[:,None,:]-M.keys[None,:,:];self.d=df.reshape(-1,3);self.dmod=tuple((self.d%M.P).T)
        self.idxflat=np.ravel_multi_index(self.dmod,(M.P,)*3);self.Q=np.tile(np.arange(M.N),M.N)
        self.c=18*M.g*np.einsum('pi,pi->p',M.keys[self.Q],self.d)
        self.gridids=tuple((M.keys%M.P).T)
        ip,iq,il,coeff,starts,cact=setup(M);self.ip=ip;self.iq=iq;self.il=il;self.cact=cact
        self.d2p=M.keys[:,None,:]-M.keys[None,:,:];self.d2mod=tuple((self.d2p%M.P).reshape(-1,3).T)
    def coeff(self,v):
        M=self.M;w=v[self.Q];size=M.P**3
        A=np.bincount(self.idxflat,w,minlength=size);B=np.bincount(self.idxflat,w*self.c**2,minlength=size);C=np.bincount(self.idxflat,w*self.c,minlength=size)
        vv=v[self.iq]*v[self.il];bc2=float(vv@(self.cact**2));bc1=float(vv@self.cact)
        arr=np.zeros((M.P,)*3);arr[self.gridids]=v;F=fftn(arr);v2=ifftn(F*F).real;v3=ifftn(F**3).real
        A2=v2[self.d2mod].reshape(M.N,M.N).sum(0)
        return A,B,C,A2,bc2,bc1,float(v3[self.gridids].sum())
    def evaluate(self,z,v,coef):
        M=self.M;A,B,C,A2,bc2,bc1,s3=coef;sv=float(v.sum())
        mean=drift(M,z)+(M.K+self.mp)*z-self.u*sv/2*z;mean[:,M.i0]+=self.H0-self.mp*self.mu+self.g*(M.K@v)
        # Gaussian Wick linear chaos
        F=M.field(z);z2=fftn(F*F,axes=(-3,-2,-1))/M.P**3;z2=z2.reshape(len(z),-1);zgrid=np.zeros_like(z2);zgrid[:,np.ravel_multi_index(self.gridids,(M.P,)*3)]=z
        K=-self.u/2*z2;K[:,0]+=self.mp-self.r-self.u*sv/2
        linear=(abs(K)**2)@A+(abs(zgrid)**2)@B-2*((K*zgrid.conj()).real)@C
        quad=2*(self.u**2/4*(abs(z)**2)@A2+bc2-self.u*bc1*z[:,M.i0].real)
        cubic=self.u**2/6*s3
        sq=np.sum(abs(mean)**2,1)+linear+quad+cubic
        assert np.min(sq)>-1e-8 and np.min(linear)>-1e-8 and np.min(quad)>-1e-8,(linear.min(),quad.min())
        return mean,sq
def checkmom(R):
    # purely mathematical Gaussian fixture; no physical trajectory samples.
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;obj=Moments(M,G,mu,H0);a=M.K+m
    rng=np.random.default_rng(3113);n=M.N;z=.04*realnoise(rng,1,n);z[:,M.i0]+=mu;v=.05/a;v[M.K==9]*=.5
    c=obj.coeff(v);md,sq=obj.evaluate(z,v,c)
    vals=[]
    for i in range(0,4096,16):
        x=z+np.sqrt(v)*realnoise(rng,16,n);b=drift(M,x)+(M.K+m)*x;b[:,M.i0]+=H0-m*mu
        vals.append(np.sum(abs(b)**2,1))
    w=np.concatenate(vals);err=abs(w.mean()-sq[0]);se=np.std(w,ddof=1)/np.sqrt(len(w));assert err<6*se,(w.mean(),sq,se)
    print('Wick moment math Gaussian fixture',R,'exact',sq[0],'math integral',w.mean(),'SE',se,flush=True)

def cond_pre(a,t,pre):
    # normalized real coordinates, future observations y1:4, X0 fixed.
    ss=pre+GAP*np.arange(5);e=np.exp(-a[:,None]*ss);v=DV/a
    cov=v[:,None,None]*(np.exp(-a[:,None,None]*abs(ss[:,None]-ss[None]))-e[:,:,None]*e[:,None,:])+NV[:,None,None]*np.eye(5)
    ct=v[:,None]*(np.exp(-a[:,None]*abs(t-ss))-np.exp(-a*t)[:,None]*e);K=np.linalg.solve(cov,ct[:,:,None])[:,:,0]
    var=v*(-np.expm1(-2*a*t))-np.sum(K*ct,1);assert np.min(var)>-1e-10
    return e,K,np.maximum(var,0.),np.exp(-a*t)
def run(R,cam,nnode=8,pretime=.04):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;obj=Moments(M,G,mu,H0);ids=np.array([G.idx[p]for p in CAM[cam]]);a=np.repeat(G.K[ids]+m,2);ar=G.K+m;neg=G.N-1-ids
    yn,logq,logpeak=math_nodes(a,nnode,202612290101+R)
    # exactly same first 8 Sobol mathematical reference nodes as full trial.
    xx=[];pins=[]
    for held,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];snap=np.load(path)['snapshots'];pins.append(rec['sha256'])
        # deterministic small subset: first, middle, last stored sample independently of value.
        ix=[0,snap.shape[1]//2,snap.shape[1]-1];xx.append(np.concatenate([snap[1,ix,c,:]for c in range(N)]))
    X=np.concatenate(xx);Xn=to_real(X[:,ids]/S);N0=len(X)
    # four intervals, 6 fixed Gauss-Legendre points; mathematical integration only.
    q,w=leggauss(6);cache=[]
    for j in range(-1,4):
      lo=0. if j==-1 else pretime+j*GAP;gap=pretime if j==-1 else GAP
      for t,wt in zip(lo+gap*(q+1)/2,w*gap/2):
        e,K,v,Et=cond_pre(a,t,pretime);vr=1/ar*(-np.expm1(-2*ar*t));vr[ids]=v[0::2]*(2*S*S);vr[neg]=vr[ids];cf=obj.coeff(vr)
        cache.append((j,t,wt,e,K,v,Et,vr,cf))
    out=[]
    for plus in (True,False):
        y=yn if plus else yn[:,::-1];U,_,end,_=sequences(y,a);lp0=evalg(prop(end,pretime,a),Xn)[0];J=np.zeros((nnode,N0));energy=np.zeros_like(J);mixed=np.zeros_like(J)
        for j,t,wt,e,K,v,Et,vr,cf in cache:
            # conditional future likelihood from next frame (j+1) up to final
            f=prop(end,pretime-t,a) if j==-1 else prop(U[j],pretime+(j+1)*GAP-t,a);_,Af,muf=f
            # normalized camera mean from Gaussian bridge with fixed full X0
            B=y[:,None,:,:]-Xn[None,:,None,:]*e.T[None,None]
            mn=Et[None,None]*Xn[None]+np.einsum('if,nkfi->nki',K,B)
            mean=np.broadcast_to(X[None],(nnode,N0,G.N)).copy();mean[:,:,G.i0]-=mu;mean*=np.exp(-ar*t);mean[:,:,G.i0]+=mu
            mean[:,:,ids]=(mn[:,:,0::2]+1j*mn[:,:,1::2])*S;mean[:,:,neg]=mean[:,:,ids].conj()
            zm=mean.reshape(-1,G.N);em=[];sq=[]
            for i in range(0,len(zm),6):
                z=zm[i:i+6];rr,ss=obj.evaluate(z,vr,cf);em.append(rr);sq.append(ss)
            mm=np.concatenate(em).reshape(nnode,N0,G.N);ss=np.concatenate(sq).reshape(nnode,N0)
            mn_d=to_real(mm[:,:,ids].reshape(-1,3)/S).reshape(nnode,N0,6)
            # ∂ log future / ∂normalized x = -A(x-center). Gaussian covariance contribution via diagonal derivative
            # pair trace of true δb Jacobian = 2(mref-r)-u(E||X||²), active trace exactly zero.
            trace=2*(m-float(M.rs[0]))-M.u*(np.sum(abs(mean)**2,2)+vr.sum())
            mix=-np.sum(mn_d*Af[:,None]*(mn-muf[:,None]),2)-np.sum(Af[:,0::2]*v[0::2],1)[:,None]*trace
            energy+=wt*ss/4;mixed+=wt*mix;J+=wt*(mix-ss/4)
        # Jensen true conditional lower per fixed x and math movie. Quadrature in time nominal.
        p0=lp0.reshape(nnode,2,-1);jj=J.reshape(nnode,2,-1);lb=p0*np.exp(jj)
        print(R,cam,'F'if plus else 'R','median J',np.median(J),'energy',np.median(energy),'mixed',np.median(mixed),'median lower / p0',np.median(lb.sum(2)/np.maximum(p0.sum(2),1e-300)),flush=True)
        out.append(dict(direction='forward'if plus else 'reverse',conditional_reference=p0.tolist(),jensen_exponent=jj.tolist(),conditional_lower=lb.tolist(),median_J=float(np.median(J)),median_energy=float(np.median(energy)),median_mixed=float(np.median(mixed)),root_marginal_nominal_ratio_to_reference=(lb.mean(2)/np.exp(logq-logpeak)[:,None]).tolist()))
    (HERE/f"R{R}_{cam}_actual_full_movie_bridge_preburn_{str(pretime).replace(chr(46),chr(112))}.json").write_text(json.dumps(dict(R=R,H=H0,cam=cam,nodes=nnode,pretime=pretime,pins=pins,initial_records_per_root=N0//2,scope='exact conditional Jensen likelihood identity, analytic Gaussian bridge drift moments; time quadrature and old static marginal nominal; math nodes only',roots=out),indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3])if len(sys.argv)>3 else 8,float(sys.argv[4])if len(sys.argv)>4 else .04)
