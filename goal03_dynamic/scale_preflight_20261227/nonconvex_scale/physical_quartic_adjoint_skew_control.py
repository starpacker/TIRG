"""True stationary forward-adjoint difference for all quartic moments:
cancels the entire second stationary density response and squared tangent terms.
Numerical diagnostic with old frozen h/ell trial, not actual certificate."""
from physical_quartic_batch_tangent import *
from quartic_first_skew_conditional import SkewConditional,GaussianSkew
from physical_weak_score_galerkin import features,apply
old=json.loads((here/'physical_weak_score_galerkin_v2.json').read_text());hcoef=np.array(old['h_coeff'])
ellcoef=np.array(json.loads((here/'centered_weak_score_gauge.json').read_text())['rows'][1]['ell_coeff'])
def grad_trial(X,only_h=False):
    b,B,odd,even=features(X);h,g,_=apply(odd,hcoef)
    F=M.field(X);DB=-.5*M.modes(F*F);DB[:,i0]-=1
    hc=h+c*B[:,i0].real;gc=g+c*DB
    if only_h:return gc
    ell,eg,_=apply(even,ellcoef)
    return hc,gc,b-g,eg
# exact coefficient of r in polynomial grad h(X+r V), degree <=4.
nodes=np.array([-2.,-1.,1.,2.]);weights=np.array([1/12,-2/3,2/3,-1/12])
def hvp(X,U,V):
    # Batch two directions; finite centered stencil exactly differentiates degree <=4.
    n=len(X);Z=np.concatenate([X+r*.125*d for d in [U,V]for r in nodes])
    G=[]
    for y in np.array_split(Z,(len(Z)+63)//64):G.append(grad_trial(y,True))
    G=np.concatenate(G).reshape(2,4,n,N)
    return np.einsum('j,ajnk->ank',weights/.125,G)
def mixed_force(X,F,KF,Us,Ua,eg):
    S,A=M.field(np.stack([Us,Ua]));gs,ga=hvp(X,Us,Ua)
    return -M.modes(F*S*A)+ga+dB(F,KF,Us,S)-gs-eg
class Adj(Chain):
    def adjstep(self,X,Vs,Va,Wa,z,trial0):
        F,KF=M.field(np.stack([X,K*X]));_,gc,a,eg=trial0
        Y=self.solveX(self.a*X+self.beta*D(X,F)+self.sig*z);FY,KFY=M.field(np.stack([Y,K*Y]))
        trial1=grad_trial(Y);_,g1,a1,e1=trial1
        Us=self.solveV(self.a*Vs+self.beta*(dC(F,Vs)+gc+g1),FY)
        Ua=self.solveV(self.a*Va+self.beta*(dC(F,Va)+a+a1),FY)
        Wa1=self.solveV(self.a*Wa+self.beta*(dC(F,Wa)+mixed_force(X,F,KF,Vs,Va,eg)+mixed_force(Y,FY,KFY,Us,Ua,e1)),FY)
        return Y,Us,Ua,Wa1,trial1
class AdjBasis(Basis):
    def response(self,F,Vs,Va,Wa,h,orient):
        Z=np.zeros_like(F)
        A=self.moments(F,Va,Z,orient)[:,:,1]
        cross=self.moments(F,Vs+Va,Wa,orient)[:,:,2]-self.moments(F,Vs,Z,orient)[:,:,2]-self.moments(F,Va,Z,orient)[:,:,2]
        return 2*(h[:,None]*A+cross),2*h[:,None]*A,2*cross
def run(seed=202612270654,n=16,h=.001):
    t=time.time();rng=np.random.default_rng(seed);B=AdjBasis();X,pr=sample(rng,n);C=Adj(h);F=Adj(h/2)
    SK=SkewConditional(B);GA=[GaussianSkew(h),GaussianSkew(h/2)]
    Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q)
    OUT=[]
    for row,x in enumerate(np.array_split(X,(n+7)//8)):
        nn=len(x);y=np.r_[x,x];Z=np.zeros_like(y);Y=[y.copy(),y.copy()];U=[Z.copy(),Z.copy()];V= [Z.copy(),Z.copy()];W=[Z.copy(),Z.copy()]
        tr=grad_trial(y);TR=[tr,tr];h0=tr[0]
        O=[y.copy(),y.copy()];OV=[Z.copy(),Z.copy()]
        films=[[[Y[l].copy()],[U[l].copy()],[V[l].copy()],[W[l].copy()],[O[l].copy()],[OV[l].copy()]]for l in range(2)]
        # coarse/fine coupled; each drift derivative from same frozen trial
        for j in range(round(.016/h)):
            z1=realnoise(rng,nn,N);z2=realnoise(rng,nn,N);z1=np.r_[z1,-z1];z2=np.r_[z2,-z2];z=(F.a*F.sig*z1+F.sig*z2)/C.sig
            for l,chain,noises in [(0,C,[z]),(1,F,[z1,z2])]:
                for zn in noises:
                    Y[l],U[l],V[l],W[l],TR[l]=chain.adjstep(Y[l],U[l],V[l],W[l],zn,TR[l]);O[l],OV[l]=GA[l].step(O[l],OV[l],zn)
            if (j+1)%round(.004/h)==0:
                for l in range(2):
                    for k,A in enumerate([Y[l],U[l],V[l],W[l],O[l],OV[l]]):films[l][k].append(A.copy())
        R=[]
        for l in range(2):
            xfilm,s,a,w,o,ov=map(np.array,films[l]);acc=np.zeros((nn,B.n,5));ident=None
            for orient in range(48):
                v=np.stack(B.response(xfilm,s,a,w,h0,orient),axis=-1).reshape(2,nn,B.n,3).mean(0)
                ou=B.moments(o,ov,np.zeros_like(o),orient)[:,:,1].reshape(2,nn,B.n).mean(0)
                ua,dc,dg=SK.eval(y[:nn],D(y[:nn]),tr[1][:nn],orient)
                control_h=v[:,:,1]-2*h0[:nn,None]*ou+2*(h0[:nn,None]*dc+dg)
                v=np.concatenate([v,control_h[:,:,None],(control_h+v[:,:,2])[:,:,None]],axis=-1)
                acc+=v/48
                if orient==B.identity:ident=v
            R.append(np.concatenate([ident,acc],axis=-1))
        OUT.append(np.stack(R));np.savez_compressed(here/f'physical_quartic_adjoint_skew_control_{seed}.npz',rows=np.concatenate(OUT,axis=1))
        print('batch',row+1,'elapsed',time.time()-t,'metric SD',np.sqrt(np.mean(np.sum((R[1][:,:,9]@L)**2,axis=1))),flush=True)
    Z=np.concatenate(OUT,axis=1);rows=[]
    for l in range(2):
        for j,k in enumerate(['identity_total','identity_h','identity_cross','identity_control_h','identity_control_total','orbit_total','orbit_h','orbit_cross','orbit_control_h','orbit_control_total']):
            V=Z[l,:,:,j]@L;m=V.mean(0);var=V.var(0,ddof=1).sum()
            rows.append(dict(level=l,method=k,metric_SD=float(np.sqrt(var)),metric_SE=float(np.sqrt(var/n)),mean_norm=float(np.linalg.norm(m)),mean_norm2_debiased=float(np.dot(m,m)-var/n)))
    d=(Z[1,:,:,9]-Z[0,:,:,9])@L
    o=dict(scope='actual stationary forward-adjoint identity, old trial reverse drift, exact discrete polynomial Hessian directional evaluations and paired numerical passive paths; no actual coefficient certificate',seed=seed,n=n,proposals=pr,h=[h,h/2],rows=rows,grid_delta_norm=float(np.linalg.norm(d.mean(0))),grid_delta_metric_SE=float(np.sqrt(d.var(0,ddof=1).sum()/n)),elapsed=time.time()-t)
    (here/'physical_quartic_adjoint_skew_control.json').write_text(json.dumps(o,indent=2)+'\n');print(o,flush=True)
if __name__=='__main__':run(n=int(os.environ.get('TIRG_N',16)),h=float(os.environ.get('TIRG_STEP','.001')))
