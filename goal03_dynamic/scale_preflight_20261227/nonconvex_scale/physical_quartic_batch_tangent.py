"""All 427 actual quartic witnesses: analytic discrete weak tangents, exact stationary
OU Poisson control and spatial orbit averaging. Numerical population pilot only."""
import numpy as np,json,time,os
from pathlib import Path
from itertools import product,permutations,combinations
from physical_weak_score_galerkin import M,K,N,i0,realnoise,sample
from fast_hodge_score_values import Fast
here=Path(__file__).resolve().parent
q=K+2.974;alpha=1.974;c=41.2
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
def D(X,F=None):
    if F is None:F=M.field(X)
    return alpha*X-M.modes(F**3)/6
def bc(X,F=None,KF=None):
    if F is None:F,KF=M.field(np.stack([X,K*X]))
    elif KF is None:KF=M.field(K*X)
    out=M.modes(F*KF)-.5*(K+c)*M.modes(F*F);out[:,i0]-=c
    return out
def dC(F,V,FL=None):
    if FL is None:FL=M.field(V)
    return alpha*V-.5*M.modes(F*F*FL)
def dB(F,KF,V,FL=None):
    if FL is None:FL=M.field(V)
    KV=M.field(K*V)
    return M.modes(FL*KF+F*KV)-(K+c)*M.modes(F*FL)
def whalf(X,F,KF,V):
    FL=M.field(V)
    return -.5*M.modes(F*FL*FL)+dB(F,KF,V,FL)-.5*c*c*X
class Chain:
    def __init__(self,h):
        self.h=h;self.a=np.exp(-q*h);self.beta=-np.expm1(-q*h)/q/2;self.sig=np.sqrt(-np.expm1(-2*q*h)/q);self.maxres=0.
    def solveX(self,base):
        Y=base.copy()
        for j in range(80):
            n=base+self.beta*D(Y);err=np.max(np.linalg.norm(n-Y,axis=1));Y=n
            if err<1e-12:break
        assert err<1e-12;self.maxres=max(self.maxres,err)
        return Y
    def solveV(self,base,F):
        V=base.copy()
        for j in range(80):
            n=base+self.beta*dC(F,V);err=np.max(np.linalg.norm(n-V,axis=1));V=n
            if err<1e-12:break
        assert err<1e-12;self.maxres=max(self.maxres,err)
        return V
    def step(self,X,V,W,z):
        F,KF=M.field(np.stack([X,K*X]));C0=D(X,F);b0=bc(X,F,KF)
        Y=self.solveX(self.a*X+self.beta*C0+self.sig*z);FY,KFY=M.field(np.stack([Y,K*Y]));b1=bc(Y,FY,KFY)
        U=self.solveV(self.a*V+self.beta*(dC(F,V)+b0+b1),FY)
        L=self.solveV(self.a*W+self.beta*(dC(F,W)+whalf(X,F,KF,V)+whalf(Y,FY,KFY,U)),FY)
        return Y,U,L
    def shifted_step(self,X,g,z):
        # independently solve full shifted nonlinear drift for finite g audit
        def df(Y):
            A=Y.copy();A[:,i0]+=g*c;F,KF=M.field(np.stack([A,K*A]))
            out=alpha*Y-M.modes(F**3)/6+g*(M.modes(F*KF)-.5*K*M.modes(F*F));out[:,i0]-=g*c
            return out
        base=self.a*X+self.beta*df(X)+self.sig*z;Y=base.copy()
        for j in range(80):
            n=base+self.beta*df(Y);err=np.max(np.linalg.norm(n-Y,axis=1));Y=n
            if err<1e-12:break
        assert err<1e-12
        return Y
class Basis:
    def __init__(self):
        self.orbits=json.loads((here/'quartic_camera_stationarity_basis.json').read_text())['orbits'];self.n=len(self.orbits)
        W=np.array([[k for k,t in w]for w in self.orbits]);T=np.array([[t for k,t in w]for w in self.orbits]);R=T.max(1)[:,None]-T
        self.W=W;self.T=T;self.R=R
        transforms=[(p,s)for p in permutations(range(3))for s in product([-1,1],repeat=3)]
        self.ix=np.array([[[M.idx[tuple(k)]for k in w]for w in W[:,:,p]*s]for p,s in transforms])
        # identity transform explicit (not necessarily first)
        self.identity=transforms.index(((0,1,2),(1,1,1)))
        self.rates=np.array([[q[M.idx[tuple(k)]]for k in w]for w in W])
        self.pair=[(i,j,*[k for k in range(4)if k not in (i,j)])for i,j in combinations(range(4),2)]
        self.op=[np.all(W[:,i]==-W[:,j],axis=1)for i,j,_,_ in self.pair]
        self.covT=[m*np.exp(-self.rates[:,i]*.004*np.abs(T[:,i]-T[:,j]))/self.rates[:,i]for m,(i,j,_,_) in zip(self.op,self.pair)]
        self.covR=[m*np.exp(-self.rates[:,i]*.004*np.abs(R[:,i]-R[:,j]))/self.rates[:,i]for m,(i,j,_,_) in zip(self.op,self.pair)]
        self.cov0=[m/self.rates[:,i]for m,(i,j,_,_) in zip(self.op,self.pair)]
        self.kappa=(np.exp(-.004*np.sum(self.rates*T,axis=1))-np.exp(-.004*np.sum(self.rates*R,axis=1)))/2
        self.psicoef=self.kappa/self.rates.sum(1)
    def wick(self,F,V,W,ix,T,cov):
        # output n_samples x n_witnesses; all proper complex detector noise integrated via latent covariance
        x=np.stack([F[T[:,j],:,ix[:,j]].T for j in range(4)],axis=-1)
        d=np.stack([V[T[:,j],:,ix[:,j]].T for j in range(4)],axis=-1)
        e=np.stack([W[T[:,j],:,ix[:,j]].T for j in range(4)],axis=-1)
        z0=np.prod(x,axis=-1);z1=np.zeros_like(z0);z2=np.zeros_like(z0)
        for j in range(4):
            oth=[k for k in range(4)if k!=j];p=np.prod(x[...,oth],axis=-1)
            z1+=d[...,j]*p;z2+=e[...,j]*p
        for j,k in combinations(range(4),2):
            oth=[l for l in range(4)if l not in [j,k]]
            z2+=d[...,j]*d[...,k]*x[...,oth[0]]*x[...,oth[1]]
        for a,(i,j,k,l)in zip(cov,self.pair):
            z0-=a*x[...,k]*x[...,l];z1-=a*(d[...,k]*x[...,l]+x[...,k]*d[...,l]);z2-=a*(e[...,k]*x[...,l]+x[...,k]*e[...,l]+d[...,k]*d[...,l])
        for p1,p2 in [(0,5),(1,4),(2,3)]:z0+=cov[p1]*cov[p2]
        return np.stack([z0.real,z1.real,z2.real],axis=-1)
    def moments(self,F,V,W,orient):
        a=self.wick(F,V,W,self.ix[orient],self.T,self.covT);b=self.wick(F,V,W,self.ix[orient],self.R,self.covR)
        return (a-b)/2
    def static(self,X,C,B,Q2,orient):
        i=self.ix[orient];Z=np.zeros_like(X);times=np.zeros_like(self.T)
        # three directional derivatives of psi, use wick degree4 and one direction.
        z=self.wick(X[None],C[None],Z[None],i,times,self.cov0)
        bc0=self.wick(X[None],B[None],Z[None],i,times,self.cov0)[:,:,1]
        q20=self.wick(X[None],Q2[None],Z[None],i,times,self.cov0)[:,:,1]
        return np.stack([z[:,:,0]*self.kappa,z[:,:,1]*self.psicoef,bc0*self.psicoef,q20*self.psicoef],axis=-1)
def audit(C,X,rng):
    z=realnoise(rng,len(X),N);Z=np.zeros_like(X);Y,V,W=C.step(X,Z,Z,z);eps=1e-4
    p=C.shifted_step(X,eps,z);m=C.shifted_step(X,-eps,z)
    return [float(np.max(abs((p-m)/(2*eps)-V))),float(np.max(abs((p+m-2*Y)/(2*eps*eps)-W)))]
def run(seed=202612270653,n=128,h=.001):
    t=time.time();rng=np.random.default_rng(seed);Bs=Basis();FST=Fast();X,pr=sample(rng,n)
    hs,ells=FST.eval(X);k=ells-.25*c*c*np.sum(abs(X)**2,axis=1)+hs*hs/2
    # exact centered k mean not known; frozen approximate offset from earlier independent seed, as prior.
    off=json.loads((here/'fixed_witness_static_stein.json').read_text())['independent_center_offset'];k-=off
    Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q)
    co=Chain(h);fi=Chain(h/2);err=audit(co,X[:4],rng)
    assert err[0]<1e-4 and err[1]<1e-3,err
    A=[]
    for row,x in enumerate(np.array_split(X,(n+15)//16)):
        nn=len(x);y=np.r_[x,x];Z=np.zeros_like(y);Y=[y.copy(),y.copy()];V=[Z.copy(),Z.copy()];W=[Z.copy(),Z.copy()];O=[y.copy(),y.copy()]
        films=[[[Y[l].copy()],[V[l].copy()],[W[l].copy()],[O[l].copy()]]for l in range(2)]
        for step in range(round(.016/h)):
            z1=realnoise(rng,nn,N);z2=realnoise(rng,nn,N);z1=np.r_[z1,-z1];z2=np.r_[z2,-z2];zc=(fi.a*fi.sig*z1+fi.sig*z2)/co.sig
            for l,chain,noises in [(0,co,[zc]),(1,fi,[z1,z2])]:
                for z in noises:Y[l],V[l],W[l]=chain.step(Y[l],V[l],W[l],z);O[l]=chain.a*O[l]+chain.sig*z
            if (step+1)%round(.004/h)==0:
                for l in range(2):
                    for j,F in enumerate([Y[l],V[l],W[l],O[l]]):films[l][j].append(F.copy())
        k0=k[row*16:row*16+nn];h0=hs[row*16:row*16+nn]
        # fallback correct indexing if array_split changes chunk size
        inds=np.array_split(np.arange(n),(n+15)//16)[row];k0=k[inds];h0=hs[inds]
        C0=D(x);B0=bc(x);Q2=-.5*c*c*x;stat0=None
        rowout=[]
        for level in range(2):
            F,Vv,Ww,O0=map(np.array,films[level]);zero=np.zeros_like(O0)
            rawid=None;ctrlid=None;acc=np.zeros((nn,Bs.n,5));parts=[]
            for j in range(48):
                P=Bs.moments(F,Vv,Ww,j).reshape(2,nn,Bs.n,3).mean(0);OU=Bs.moments(O0,zero,zero,j).reshape(2,nn,Bs.n,3).mean(0)[:,:,0]
                stat=Bs.static(x,C0,B0,Q2,j)
                raw=2*(k0[:,None]*P[:,:,0]+h0[:,None]*P[:,:,1]+P[:,:,2])
                # physical stationary exact identity with ψγ, and coupled OU conditional mean replacement
                controlled=2*(k0[:,None]*(P[:,:,0]-OU+stat[:,:,1])+h0[:,None]*(P[:,:,1]+stat[:,:,2])+P[:,:,2]+stat[:,:,3])
                parts=np.stack([raw,controlled,2*k0[:,None]*(P[:,:,0]-OU+stat[:,:,1]),2*h0[:,None]*(P[:,:,1]+stat[:,:,2]),2*(P[:,:,2]+stat[:,:,3])],axis=-1)
                acc+=parts/48
                if j==Bs.identity:rawid=raw;ctrlid=controlled
            rowout.append(np.concatenate([rawid[:,:,None],ctrlid[:,:,None],acc],axis=-1))
        A.append(np.stack(rowout))
        print('batch',row+1,'elapsed',time.time()-t,'metric ctrl SD',np.sqrt(np.mean(np.sum((rowout[1][:,:,3]@L)**2,axis=1))),flush=True)
        np.savez_compressed(here/f'physical_quartic_batch_tangent_{seed}.npz',rows=np.concatenate(A,axis=1))
    R=np.concatenate(A,axis=1);names=['raw_identity','controlled_identity','raw_orbit','controlled_orbit','k_part','h_part','second_part'];out=[]
    for l in range(2):
        for j,name in enumerate(names):
            z=R[l,:,:,j]@L;center=z.mean(0);var=np.sum(z.var(0,ddof=1));out.append(dict(level=l,method=name,norm_mean=float(np.linalg.norm(center)),metric_SD=float(var**.5),metric_SE=float((var/n)**.5),mean_norm2_debiased=float(np.dot(center,center)-var/n),max_raw_coordinate_SE=float(np.max(R[l,:,:,j].std(0,ddof=1)/np.sqrt(n)))))
    d=(R[1,:,:,3]-R[0,:,:,3])@L;dd=d.mean(0)
    out0=dict(scope='all 427 actual four-moment derivative trial, physical passive numerical dynamics analytic discrete tangents and stationary identity, no population/continuum cert',seed=seed,n=n,proposals=pr,h=[h,h/2],gauge=c,step_audit=err,linear_solve_maxres=max(co.maxres,fi.maxres),rows=out,paired_grid_norm=float(np.linalg.norm(dd)),paired_grid_metric_SE=float(np.sqrt(np.sum(d.var(0,ddof=1))/n)),elapsed=time.time()-t)
    (here/'physical_quartic_batch_tangent.json').write_text(json.dumps(out0,indent=2)+'\n');print(out0,flush=True)
if __name__=='__main__':run(n=int(os.environ.get('TIRG_N',128)))
