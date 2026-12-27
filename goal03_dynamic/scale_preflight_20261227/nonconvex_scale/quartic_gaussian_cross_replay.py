"""Independent conditional mixed (symmetric-skew) Gaussian cross tangent reference.
Same initial physical Gibbs draws and OU innovations as adjoint control; variance diagnostic."""
from physical_quartic_batch_tangent import *
from fast_hodge_score_values import Fast
from quartic_first_skew_conditional import GaussianSkew
class CrossRef:
    def __init__(self,h,fast):
        self.C=Chain(h);self.fast=fast;self.S=fast.S
    def eg(self,X):
        S=self.S;dh=np.zeros_like(X)
        for p,e,wt,g0,b,c0,ss,T in self.fast.enodes:
            Y=X*e;g=np.zeros_like(Y)if p==2 else S.DG(Y,Y)/2;g[:,i0]+=g0
            A=S.sk.act(Y,g)+b*Y;QY=S.q*Y
            _,aQ=S.DA(Y,g,b,QY,p);G=np.zeros_like(X)
            if p==4:
                er=np.zeros_like(Y);er[:,i0]=1
                G+=c0*S.DG(Y,er)+4*T*Y
            dh+=wt*e*(-S.q*A-aQ+G)
        return dh
    def fields(self,X):
        F,KF=M.field(np.stack([X,K*X]));b=M.modes(F*KF)-.5*K*M.modes(F*F);_,dh=self.S.h0(X)
        s=self.S.G0(X);a=b-dh
        return F,KF,s,a,self.eg(X)
    def force(self,X,I,Vs,Va):
        F,KF,s,a,eg=I;GA=self.S.DG(X,Va);GS=self.S.DG(X,Vs)
        return GA+dB(F,KF,Vs)-GS-eg
    def batch(self,X,noise):
        Y=[X.copy()]
        for z in noise:Y.append(self.C.a*Y[-1]+self.C.sig*z)
        Y=np.stack(Y);nt,nn,_=Y.shape
        # Precompute fields on all discrete times in modest batches.
        vals=[]
        for x in np.array_split(Y.reshape(-1,N),((nt*nn)+31)//32):
            vals.append(self.fields(x))
        A=[np.concatenate([r[j]for r in vals]).reshape((nt,nn)+vals[0][j].shape[1:])for j in range(5)]
        U=np.zeros_like(X);V=U.copy();W=U.copy();Ufilm=[U.copy()];Vfilm=[V.copy()];Wfilm=[W.copy()]
        for j in range(nt-1):
            i0=[a[j]for a in A];i1=[a[j+1]for a in A]
            Un=self.C.a*U+self.C.beta*(i0[2]+i1[2]);Vn=self.C.a*V+self.C.beta*(i0[3]+i1[3])
            W=self.C.a*W+self.C.beta*(self.force(Y[j],i0,U,V)+self.force(Y[j+1],i1,Un,Vn))
            U,V=Un,Vn;Ufilm.append(U.copy());Vfilm.append(V.copy());Wfilm.append(W.copy())
        sub=round(.004/self.C.h)
        return Y[::sub],np.array(Ufilm)[::sub],np.array(Vfilm)[::sub],np.array(Wfilm)[::sub]
def run(seed=202612270654,n=16,h=.002):
    t=time.time();rng=np.random.default_rng(seed);B=Basis();X,pr=sample(rng,n);F=Fast(2.974,41.2);R=[CrossRef(h,F),CrossRef(h/2,F)]
    # independent derivative audit of scalar-only exact quadrature gradient.
    x0=X[:2];_,g,_=F.S.eval(x0,F.S.C(x0));err=float(np.max(abs(g-R[0].eg(x0))));assert err<1e-9
    old=np.load(here/'physical_quartic_adjoint_skew_control_202612270654.npz')['rows'];Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q)
    out=[]
    for row,x in enumerate(np.array_split(X,(n+7)//8)):
        nn=len(x);y=np.r_[x,x];noise=[[],[]]
        for j in range(round(.016/h)):
            z1=realnoise(rng,nn,N);z2=realnoise(rng,nn,N);z1=np.r_[z1,-z1];z2=np.r_[z2,-z2];z=(R[1].C.a*R[1].C.sig*z1+R[1].C.sig*z2)/R[0].C.sig
            noise[0].append(z);noise[1].extend([z1,z2])
        r=[]
        for l in range(2):
            Y,U,V,W=R[l].batch(y,noise[l]);Z=np.zeros_like(Y);acc=np.zeros((nn,B.n))
            for orient in range(48):
                cross=B.moments(Y,U+V,W,orient)[:,:,2]-B.moments(Y,U,Z,orient)[:,:,2]-B.moments(Y,V,Z,orient)[:,:,2]
                acc+=2*cross.reshape(2,nn,B.n).mean(0)/48
            r.append(acc)
        out.append(np.stack(r));print('batch',row+1,'elapsed',time.time()-t,flush=True)
    A=np.concatenate(out,axis=1);rows=[]
    for l in range(2):
        p=old[l,:,:,7]@L # actual adjoint orbit_cross
        u=A[l]@L
        a=p-p.mean(0);b=u-u.mean(0);beta=np.sum(a*b)/np.sum(b*b)
        sd=lambda v:float(np.sqrt(np.sum(v.var(0,ddof=1))))
        rows.append(dict(level=l,physical_cross_SD=sd(p),gaussian_cross_SD=sd(u),paired_residual_SD=sd(p-u),training_beta=float(beta),training_optimal_SD=sd(p-beta*u),physical_mean_norm=float(np.linalg.norm(p.mean(0))),residual_mean_norm=float(np.linalg.norm((p-u).mean(0)))))
    res=dict(scope='same Gaussian future-noise comparison of mixed cross tangent on actual physical initial fields, not conditional mean control yet',seed=seed,n=n,proposals=pr,eg_replay=err,rows=rows,elapsed=time.time()-t)
    (here/'quartic_gaussian_cross_replay.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(here/f'quartic_gaussian_cross_replay_{seed}.npz',rows=A,actual=old[:,:,:,7])
    print(res,flush=True)
if __name__=='__main__':run()
