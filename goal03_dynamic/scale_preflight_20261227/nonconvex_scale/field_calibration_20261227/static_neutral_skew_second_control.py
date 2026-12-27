"""One more exact stationary control Lr, using the true full generator.
Frozen training-root coefficients, evaluated on the other root, coarse/fine together.
No new acquisitions or physical simulation.
"""
from static_neutral_skew_poisson_control import *
from static_drift_moment_diagnostic import jac_col
from scipy.fft import fftn
import sympy as sy
from functools import lru_cache

def to_real(a):
    return np.stack([a.real,a.imag],axis=-1).reshape(len(a),-1)

@lru_cache(None)
def basis(cam,rates):
    x=sy.symbols('x:6',real=True);z=[x[2*i]+sy.I*x[2*i+1] for i in range(3)]
    f=[x[2*i]**2+x[2*i+1]**2 for i in range(3)]
    n=CLOSURE[cam];k=abs(n);g=sy.expand(sy.re(sy.prod((z[i] if n[i]>0 else sy.conjugate(z[i]))**int(k[i]) for i in range(3))))
    f.append(g);om=float(np.dot(k,rates));out=[]
    for i,j in PAIRS:
        if j==3:
            a=(om-2*rates[i])/(om+2*rates[i]);bet=4*D[i]*(1+a*(1+k[i]))/om
            c=[((1-a)*f[i]-bet)*sy.diff(f[j],v)-(1+a)*f[j]*sy.diff(f[i],v) for v in x]
        else:
            a=(rates[j]-rates[i])/(rates[i]+rates[j]);bet=2*D[j]*(a-1)/rates[i];gam=2*D[i]*(a+1)/rates[j]
            c=[((1-a)*f[i]-gam)*sy.diff(f[j],v)-((1+a)*f[j]+bet)*sy.diff(f[i],v) for v in x]
        c=[sy.expand(t)for t in c]
        jc=[[sy.diff(t,v)for v in x]for t in c]
        lap=[sum(float(D[i//2])*sy.diff(t,v,2)for i,v in enumerate(x))for t in c]
        out.append(sy.lambdify(x,c+sum(jc,[])+lap,modules='numpy',cse=True))
    return out

def drift_derivative(M,X,B):
    F,KF,FB,KFB=M.field(np.stack([X,M.K*X,B,M.K*B]))
    ab,sq,cube=M.modes(np.stack([FB*KF+F*KFB,F*FB,F*F*FB]))
    return -(M.K+float(M.rs[0]))*B+M.g*(ab-M.K*sq)-M.u*cube/2

def parts(M,X,B,cam):
    ps=CAM[cam];ids=[M.idx[p]for p in ps];rates=M.K[ids]+M.m[0]
    z=X[:,ids]/S;bb=B[:,ids]/S;db=bb+z*rates
    x=to_real(z);b=to_real(bb);dr=to_real(db)
    LB=drift_derivative(M,X,B)[:,ids]-M.u*M.N*X[:,ids]+rates*B[:,ids]
    Ldr=to_real(LB/S)
    F=M.field(X);sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
    J=np.zeros((len(X),6,6))
    for j,p in enumerate(ps):
        Jp=jac_col(M,X,sq,p);Jm=jac_col(M,X,sq,tuple(-v for v in p))
        J[:,:,2*j]=to_real((Jp[:,ids]+Jm[:,ids])*(S[j]/S))
        J[:,:,2*j+1]=to_real(1j*(Jp[:,ids]-Jm[:,ids])*(S[j]/S))
    J+=np.diag(np.repeat(rates,2))[None]
    return x,b,dr,Ldr,J

def evaluate2(M,X,B,cam):
    x,b,dr,Ldr,J=parts(M,X,B,cam);rates=tuple(float(M.K[M.idx[p]]+M.m[0])for p in CAM[cam])
    orig=evaluate(M,X,B,cam);rows=[]
    for k,fun in enumerate(basis(cam,rates)):
        y=np.stack([np.broadcast_to(v,(len(x),)) for v in fun(*x.T)],axis=1)
        C=y[:,:6];Jc=y[:,6:42].reshape(len(x),6,6);lap=y[:,42:]
        Lc=np.einsum('nij,nj->ni',Jc,b)+lap
        r=np.einsum('ni,ni->n',C,dr)
        Lr=np.einsum('ni,ni->n',Lc,dr)+np.einsum('ni,ni->n',C,Ldr)+2*np.einsum('nij,nij,j->n',Jc,J,np.repeat(D,2))
        assert np.allclose(r,orig[:,k,1],atol=1e-8,rtol=1e-9)
        rows.append(Lr)
    return np.concatenate([orig,np.stack(rows,axis=1)[...,None]],axis=2)
def check():
    # Nonphysical deterministic Fourier states and low directional perturbations.
    rng=np.random.default_rng(2727);M=FieldStrang(3,*PARAM[3],H).model
    v=np.arange(M.N)-M.i0
    X=(.001*np.cos(v)+.001j*np.sin(v))[None,:];B=drift(M,X)
    # exact drift Jacobian direction and full trace on a sparse state via finite changes:
    eps=1e-6;fd=(drift(M,X+eps*B)-drift(M,X-eps*B))/(2*eps)
    e=np.max(abs(fd-drift_derivative(M,X,B)))
    assert e<1e-7,e
    # full real Laplace of r from deterministic finite differences (all modes).
    cam='B';r0=evaluate(M,X,B,cam)[...,1];e2=0;h=1e-4
    def rr(x):return evaluate(M,x,drift(M,x),cam)[...,1]
    l=(rr(X+h*B)-rr(X-h*B))/(2*h)
    for p in range(M.i0,M.N):
        Y=np.zeros_like(X)
        if p==M.i0:
            Y[:,p]=1.;l+=(rr(X+h*Y)-2*r0+rr(X-h*Y))/h**2
        else:
            for a in (1,1j):
                Y[:,p]=a/np.sqrt(2);Y[:,M.N-1-p]=a.conjugate()/np.sqrt(2)
                l+=(rr(X+h*Y)-2*r0+rr(X-h*Y))/h**2
    exact=evaluate2(M,X,B,cam)[...,5];e2=float(np.max(abs(l-exact)))
    assert e2<.03,e2
    print('Deterministic full generator FD max',e,e2,flush=True)

def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;roots=[];pins=[]
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256'])
        snap=np.load(p)['snapshots'];lev=[]
        for l in range(2):
          ch=[]
          for c in range(N):
            X=snap[l,:,c,:];o=[]
            for j in range(0,len(X),8):
                Y=X[j:j+8];B=drift(M,Y);o.append([evaluate2(M,Y,B,cam)for cam in CAM])
            ch.append(np.concatenate(o,axis=1))
          lev.append(ch)
        roots.append(lev)
    # root, level, chain, camera, sample, pair, column.
    Q=np.array(roots);out=[]
    for train in range(2):
        A=Q[train,1].transpose(0,2,1,3,4).reshape(-1,*Q.shape[3:4],len(PAIRS),6)
        a=A[...,1];z=A[...,5];ac=a-a.mean(0);zc=z-z.mean(0)
        c=(ac*zc).mean(0)/(zc*zc).mean(0)
        vals=[]
        for lev in range(2):
            V=Q[1-train,lev];v=V[...,1]-c[None,:,None,:]*V[...,5]
            norm=np.sqrt(V[...,3].mean((0,2))*V[...,4].mean((0,2)))
            old=V[...,1];samples=np.stack([old.mean(2),v.mean(2)],axis=-1)
            varratio=np.var(old,axis=2,ddof=1).mean(0)/np.var(v,axis=2,ddof=1).mean(0)
            vals.append(dict(held_chain_normalized=samples.tolist(),normalization=norm.tolist(),mean=(samples.mean(0)/norm[...,None]).tolist(),se=(samples.std(0,ddof=1)/2/norm[...,None]).tolist(),variance_ratio=varratio.tolist()))
        out.append(dict(train_root=train,coefficients=c.tolist(),coarse_fine=vals))
    print(R,'fine closure root crossfit mean(first,second)',[np.round(np.array(f['coarse_fine'][1]['mean'])[:,[2,4,5]],4).tolist()for f in out], 'variance ratio',[np.round(np.array(f['coarse_fine'][1]['variance_ratio'])[:,[2,4,5]],2).tolist()for f in out],flush=True)
    (HERE/f'R{R}_static_neutral_skew_second_control.json').write_text(json.dumps(dict(R=R,scope='old approved unordered static snapshots; exact Lr control at true stationarity, finite-step data only, no new acquisitions',raw_sha256=pins,results=out),indent=2)+'\n')
if __name__=='__main__':
    check()
    for R in PARAM:main(R)
