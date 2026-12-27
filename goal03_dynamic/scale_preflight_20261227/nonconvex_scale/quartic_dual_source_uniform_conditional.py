"""Exact scalar stationary source identity and uniform-mode conditional quadrature.
Numerical quadrature preflight; no population error or deterministic mean certificate."""
from quartic_dual_combined_fee import *
from passive_mehler_potential import Potential
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import csr_matrix
def run14(seed=202612270655,n=32):
 t=time.time();ws,A,rot,L=run();Z=np.load(here/'quartic_dual_galerkin_correction.npz');coef=Z['whitened'];sel=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])];W=A@L
 # Compile the sum of chi0 (old Wick) and chi1 (comparison Wick) to raw orbit polynomials.
 @lru_cache(None)
 def raw(w,which):
    if not w:return (((),1.),)
    qv=qold if which==0 else qnew;i=w[0];r=w[1:];o=defaultdict(float)
    for u,c in raw(r,which):o[(i,)+u]+=c
    for j,k in enumerate(r):
      if i+k==N-1:
       for u,c in raw(r[:j]+r[j+1:],which):o[u]-=c/float(qv[i])
    return tuple(o.items())
 p={}
 for j,w in enumerate(ws):
    for u,c in raw(w,0):
       if u not in p:p[u]=np.zeros(W.shape[1])
       p[u]+=c*W[j]/float(sum(qold[k]for k in w))
 for j,w in enumerate(sel):
    for u,c in raw(w,1):
       if u not in p:p[u]=np.zeros(W.shape[1])
       p[u]+=c*coef[j]/Z['scales'][j]
 ww=list(p);P=np.array([p[w]for w in ww])
 def eval_chi(X):
    out=np.zeros((len(X),len(ww)))
    for r in [1,3,5,7]:
       ids=np.array([j for j,w in enumerate(ww)if len(w)==r]);U=np.array([ww[j]for j in ids])
       for start in range(0,len(ids),128):
          i=ids[start:start+128];w=U[start:start+128];z=np.zeros((len(X),len(i)))
          for g in rot:z+=np.prod(X[:,g[w]],axis=-1).real/48
          out[:,i]=z
    return out@P
 Q=Potential(3.5)
 def source(X):
    # div_mu R1 = -grad h1·C_H, hence E R1·grad chi = E chi grad h1·C_H.
    v=[]
    for x in np.array_split(X,(len(X)+31)//32):
       _,gh=Q.h1(x);C=Q.C(x);v.append(dot(gh,C)[:,None]*eval_chi(x))
    return np.concatenate(v)
 rng=np.random.default_rng(seed);X,pr=sample(rng,n);raw_source=source(X)
 Y=X.copy();Y[:,i0]=0;F0=M.field(Y);a=1+.5*np.sum(abs(Y)**2,axis=1);b=np.mean(F0**3,axis=tuple(range(1,F0.ndim)))/6
 z,w=leggauss(128);z=z*8;w=w*8
 nodes=[];weights=[];audit=[]
 for aa,bb in zip(a,b):
    p=w*np.exp(-z**4/24-aa*z*z/2-bb*z);p/=p.sum()
    # Lanczos on diagonal quadrature grid provides exact degree<=15 for represented measure.
    x=np.sqrt(p);last=np.zeros_like(x);beta=0.;diag=[];off=[]
    for j in range(8):
       v=z*x-beta*last;alpha=np.dot(v,x);v-=alpha*x;new=np.linalg.norm(v);diag.append(alpha)
       if j<7:off.append(new)
       last,x=x,v/new;beta=new
    tn,U=eigh_tridiagonal(diag,off);wt=U[0]**2;nodes.append(tn);weights.append(wt)
    audit.append(max(abs(np.dot(wt,tn**j)-np.dot(p,z**j))/max(1,abs(np.dot(p,z**j)))for j in range(16)))
 nodes=np.array(nodes);weights=np.array(weights);Ys=np.repeat(Y,8,axis=0);Ys[:,i0]=nodes.ravel();cs=source(Ys).reshape(n,8,-1);res=np.sum(weights[:,:,None]*cs,axis=1)
 def info(v):return dict(mean_norm=float(np.linalg.norm(v.mean(0))),metric_SE=float(np.sqrt(np.sum(v.var(0,ddof=1))/n)),RMS=float(np.linalg.norm(v)/np.sqrt(n)))
 out=dict(scope='scalar source exact stationary identity with numerical conditional uniform quadrature, empirical only',seed=seed,n=n,proposals=pr,nodes=8,max_relative_moment_replay=float(max(audit)),raw_scalar=info(raw_source),conditional_scalar=info(res),elapsed=time.time()-t)
 (here/'quartic_dual_source_uniform_conditional.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'quartic_dual_source_uniform_conditional_{seed}.npz',raw=raw_source,conditional=res);print(out,flush=True)
if __name__=='__main__':run14()
