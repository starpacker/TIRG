"""Gaussian-centered transport identity for tilted ν3 mass derivative, no actual μ claim."""
from prep_weights import *
from stationary_chaos_filter import r3e,D,lin
from analytic_log_control import aq,trq,centered_drift,modes
from fractions import Fraction as Fr

def gradlogw(Y):
    B=len(Y);de=2*aq[None]*Y-(modes(fields(Y)**3)-3*trq*Y)/6
    do=np.broadcast_to(lin[::-1][None],Y.shape).astype(complex).copy()
    i,j,k=D.T
    val=3*r3e[None]*Y[:,i]*Y[:,j]
    for p in range(B):np.add.at(do[p],122-k,val[p])
    out=[]
    for s in (1,-1):
        X=Y.copy();X[:,61]+=s*b
        ss=np.sqrt(X[:,61].real**2/40+np.sum(abs(X[:,np.arange(N)!=61])**2,axis=1))
        gr=X.copy();gr[:,61]/=40
        radial=10.25*np.maximum(ss-3.5,0)[:,None]*gr
        out.append(de+s*do-radial)
    return np.stack(out,axis=1)

def transported(Y):
    X=np.repeat(Y[:,None],2,axis=1);X[:,0,61]+=b;X[:,1,61]-=b
    H=-X/(2*q[None,None,:]);H[...,61]-=np.array([b,-b])[None]/(2*q[61])
    # H=-Q^-1 Y/2 - sign b Q^-1 e0, not -Q^-1 X/2. It exactly transports tilted Gaussian.
    S=np.sum((H.conj()*gradlogw(Y)).real,axis=2)
    A=.5*np.sum(abs(X)**2,axis=2)
    return X,H,S,A

def run(seed,n=2048):
    rng=np.random.default_rng(seed);start=time.time();Ws=[];Ss=[];As=[];Xs=[];Hs=[]
    for k in range(0,n,128):
        Y=gamma(rng,min(128,n-k));W=weights(Y);X,H,S,A=transported(Y)
        Ws.append(W);Ss.append(S);As.append(A);Xs.append(X);Hs.append(H)
    W=np.concatenate(Ws);S=np.concatenate(Ss);A=np.concatenate(As);X=np.concatenate(Xs);H=np.concatenate(Hs)
    def wm(F):return np.sum(W*F,axis=0)/W.sum(0)
    smean=wm(S);amean=wm(A)
    score=S-smean[None];raw=-A+amean[None]
    # derivative moment f=norm² via transport plus covariance residual vs exact reweighting.
    F=2*A;df=2*np.sum((X.conj()*H).real,axis=2)
    # covariance sign conventions: derivative via chain rule + residual s.
    full=wm(F*raw);trans=wm(df+F*score)
    # gradient finite-difference, separate sign.
    Y=gamma(rng,8);R=gamma(rng,8);G=gradlogw(Y);eps=1e-6
    fd=(initial(Y+eps*R)-initial(Y-eps*R)).T/(2*eps)
    err=np.max(abs(fd-np.sum((G.conj()*R[:,None]).real,axis=-1)));assert err<1e-7
    out=dict(scope='exact Gaussian transport for ideal ν3 mass tilt, residual score diagnostics; no true stationary μ derivative',seed=seed,n=n,residual_score_var=wm(score**2).tolist(),raw_score_var=wm(raw**2).tolist(),score_gain=(wm(raw**2)/wm(score**2)).tolist(),norm2_slope_direct=full.tolist(),norm2_slope_transport=trans.tolist(),transport_component=wm(df).tolist(),score_component=wm(F*score).tolist(),gradient_directional_error=float(err),elapsed=time.time()-start)
    np.savez_compressed(here/f'transport_{seed}.npz',weights=W,score=S,energy=A,H0=H);print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed in (202612270534,202612270535):
        out.append(run(seed));(here/'prep_mass_transport.json').write_text(json.dumps(out,indent=2)+'\n')
