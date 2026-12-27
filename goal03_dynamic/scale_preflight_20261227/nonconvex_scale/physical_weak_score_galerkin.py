"""Passive Gibbs Galerkin diagnostic of h and ell, physical R3, no active KL estimate.
Exact-in-law rejection design, floating FFT/rejection, independent fit/held draws."""
from active_calibration import Model,realnoise
import numpy as np,json,time
from pathlib import Path
from scipy.linalg import lstsq
here=Path(__file__).resolve().parent
M=Model(3,[1.],1);K=M.K;i0=M.i0;N=M.N
shells=[k for k in np.unique(K) if k>0]
triad=[]
for k in range(N):
    ij=[(i,M.idx.get(tuple(-M.keys[k]-M.keys[i]),-1)) for i in range(N)]
    ij=np.array([(i,j) for i,j in ij if j>=0],int);i,j=ij.T
    triad.append((i,j))
def ou_features(X):
    z=X[:,i0].real;out=[]
    for m in [1.,2.,4.,8.]:
        Q=K+m;grad=np.zeros_like(X);lapcoef=0.
        for k,(i,j)in enumerate(triad):
            kij=(K[i]+K[j]-K[k])/2
            kik=(K[i]+K[k]-K[j])/2
            kjk=(K[j]+K[k]-K[i])/2
            c=(Q[k]*kij+Q[j]*kik+Q[i]*kjk)/(3*(Q[k]+Q[i]+Q[j]))
            grad[:,N-1-k]=3*((X[:,i]*X[:,j])@c)
            if k==i0:lapcoef=6*c.sum()
        val=np.sum((grad.conj()*X).real,axis=1)/3
        out.append((val,grad,lapcoef*z))
    return out
def features(X):
    F,KF=M.field(np.stack([X,K*X]));b=M.modes(F*KF)-.5*K*M.modes(F*F)
    B=-(1+K)*X-M.modes(F**3)/6
    z=X[:,i0].real;Y=X.copy();Y[:,i0]=0;U,V=M.field(np.stack([Y,K*Y]))
    def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
    def mul(f,g):
        a,A,l=f;c,C,m=g
        return a*c,A*c[:,None]+C*a[:,None],l*c+m*a+2*dot(A,C)
    Z=[]
    for p in range(1,7):
        grad=np.zeros_like(X);grad[:,i0]=p*z**(p-1)
        Z.append((z**p,grad,p*(p-1)*z**(p-2) if p>1 else z*0))
    E=[]
    for k in shells:
        mask=K==k;v=X*mask;E.append((dot(v,v),2*v,z*0+2*mask.sum()))
    # nonzero triads, translation invariance fixes Laplacian to zero.
    C=[]
    for m in range(4):
        f=U**(3-m)*V**m
        grad=np.zeros_like(X)
        if m<3:grad+=(3-m)*M.modes(U**(2-m)*V**m)
        if m>0:grad+=m*K*M.modes(U**(3-m)*V**(m-1))
        grad[:,i0]=0;C.append((f.mean(axis=(-3,-2,-1)),grad,z*0))
    OU=ou_features(X)
    odd=[Z[0],Z[2],Z[4]]+C+OU+[mul(Z[p],e)for p in [0,2] for e in E]+[mul(Z[0],mul(e,f))for i,e in enumerate(E) for f in E[i:]]
    even=[Z[1],Z[3],Z[5]]+E+[mul(Z[p],e)for p in [1,3] for e in E]+[mul(e,f)for i,e in enumerate(E)for f in E[i:]]+[mul(Z[0],c)for c in C+OU]
    def pack(fs):
        a,A,l=map(np.array,zip(*fs));L=l+np.einsum('fbi,bi->fb',A.conj(),B).real
        return a.T,A.transpose(1,0,2),L.T
    return b,B,pack(odd),pack(even)
def sample(rng,n):
    out=[];proposals=0
    # exact passive Gibbs vs quadratic mass 1 reference, weight <=1.
    while sum(len(x)for x in out)<n:
        X=realnoise(rng,128,N)/np.sqrt(1+K);F=M.field(X);logw=-np.mean(F**4,axis=(-3,-2,-1))/24
        ok=np.log(rng.random(len(X)))<logw;out.append(X[ok]);proposals+=len(X)
    return np.concatenate(out)[:n],proposals
def make(rng,n):
    X,p=sample(rng,n);rows=[features(x) for x in np.array_split(X,(n+31)//32)]
    b=np.concatenate([x[0]for x in rows]);B=np.concatenate([x[1]for x in rows])
    fs=[tuple(np.concatenate([x[i][j]for x in rows])for j in range(3))for i in [2,3]]
    return b,B,*fs,p
def fit(L,target):
    scale=np.sqrt(np.mean(L**2,axis=0));c,_,rank,_=lstsq(L/scale,target,cond=1e-9)
    return c/scale,rank
def apply(F,c):
    a,G,L=F;return a@c,np.einsum('bfi,f->bi',G,c),L@c
def stats(v):
    return dict(mean=float(np.mean(v)),L2=float(np.mean(v**2)**.5),L4=float(np.mean(v**4)**.25))
def run():
    rng=np.random.default_rng(202612270608);t=time.time()
    b,B,odd,even,p=make(rng,768);d=np.sum((b.conj()*B).real,axis=1);c1,r1=fit(odd[2],d);h,dh,Lh=apply(odd,c1);a=b-dh;s=np.sum((a.conj()*dh).real,axis=1);c2,r2=fit(even[2],s)
    b,B,odd,even,q=make(rng,768);d=np.sum((b.conj()*B).real,axis=1);h,dh,Lh=apply(odd,c1);a=b-dh;s=np.sum((a.conj()*dh).real,axis=1);ell,de,Le=apply(even,c2);j=h[:,None]*a-de
    out=dict(scope='actual original R3 passive Gibbs draws, weak-score polynomial residual feasibility, no quantitative confidence or finite-drive camera KL',seed=202612270608,n_train=768,n_held=768,proposals=[p,q],rank=[r1,r2],size=[len(c1),len(c2)],h_coeff=c1.tolist(),ell_coeff=c2.tolist(),d=stats(d),r1=stats(d-Lh),r2_trial=stats(s-Le),h=stats(h),grad_h=stats(np.linalg.norm(dh,axis=1)),solenoidal_trial=stats(np.linalg.norm(a,axis=1)),second_current_trial=stats(np.linalg.norm(j,axis=1)),ell=stats(ell),grad_ell=stats(np.linalg.norm(de,axis=1)),elapsed=time.time()-t)
    (here/'physical_weak_score_galerkin_v2.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items()if not k.endswith('coeff')},indent=2),flush=True)
if __name__=='__main__':run()
