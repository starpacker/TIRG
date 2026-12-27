"""True conditional Poincare residual projection diagnostic (not a population bound).
Bayes estimate F0(z) from exact passive marginal nonuniform draws."""
from quartic_dual_combined_fee import *
from numpy.polynomial.legendre import leggauss
def run23(seed=202612270655,n=128):
    t=time.time();ws,A,rot,L=run();W=A@L;Z=np.load(here/'quartic_dual_galerkin_correction.npz');coef=Z['coef'];sel=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])]
    G=W.T@Z['gram']@W;ev,V=np.linalg.eigh((G+G.T)/2);direction=V[:,-1];w0=W@direction;w1=coef@w0
    p={}
    @lru_cache(None)
    def raw(w,which):
       if not w:return (((),1.),)
       qv=qold if which==0 else qnew;i=w[0];r=w[1:];o=defaultdict(float)
       for u,c in raw(r,which):o[(i,)+u]+=c
       for j,k in enumerate(r):
          if i+k==N-1:
             for u,c in raw(r[:j]+r[j+1:],which):o[u]-=c/float(qv[i])
       return tuple(o.items())
    for j,w in enumerate(ws):
       for u,c in raw(w,0):
          if u not in p:p[u]=np.zeros(2)
          p[u][0]+=c*w0[j]/float(sum(qold[k]for k in w))
    for j,w in enumerate(sel):
       for u,c in raw(w,1):
          if u not in p:p[u]=np.zeros(2)
          p[u][1]+=c*w1[j]/Z['scales'][j]
    ww=list(p);P=np.array([p[w]for w in ww])
    def evaluate(X):
       C0=(2.974-1)*X-M.modes(M.field(X)**3)/6;B=C0-q*X
       z=np.zeros((len(X),len(ww),2))
       for r in [1,3,5,7]:
          ids=np.array([j for j,w in enumerate(ww)if len(w)==r]);U=np.array([ww[j]for j in ids])
          for st in range(0,len(ids),128):
             i=ids[st:st+128];w=U[st:st+128];a=np.zeros((len(X),len(i),2))
             for g in rot:
                ix=g[w];x=X[:,ix];c=C0[:,ix];b=B[:,ix];d0=np.zeros(x.shape[:2],complex);d1=d0.copy()
                for k in range(r):
                   rem=[h for h in range(r)if h!=k];prod0=np.prod(x[:,:,rem],axis=-1)if rem else 1
                   d0+=c[:,:,k]*prod0;d1+=b[:,:,k]*prod0
                for k,l in combinations(range(r),2):
                   rem=[h for h in range(r)if h not in [k,l]];d1+=2*(ix[:,k]+ix[:,l]==N-1)*np.prod(x[:,:,rem],axis=-1)
                a[:,:,0]+=d0.real/48;a[:,:,1]+=d1.real/48
             z[:,i]=a
       return z[:,:,0]@P[:,0]+z[:,:,1]@P[:,1]
    rng=np.random.default_rng(seed);X,pr=sample(rng,n);F=evaluate(X);Y=X.copy();Y[:,i0]=0;Fy=M.field(Y)
    a=1+.5*np.sum(abs(Y)**2,axis=1);b=np.mean(Fy**3,axis=tuple(range(1,Fy.ndim)))/6
    nodes,w=leggauss(128);nodes*=8;w*=8
    norm=np.sum(w[None,:]*np.exp(-nodes[None,:]**4/24-a[:,None]*nodes[None,:]**2/2-b[:,None]*nodes[None,:]),axis=1)
    zn,zw=leggauss(31);zn*=3.5;zw*=3.5;rows=[];masses=[]
    for z0 in zn:
       xx=Y.copy();xx[:,i0]=z0;values=evaluate(xx);wt=np.exp(-z0**4/24-a*z0*z0/2-b*z0)/norm
       marg=float(wt.mean());avg=float(np.sum(wt*values)/np.sum(wt))
       rows.append(dict(z=float(z0),weight=marg,mean=avg,eff_n=float(wt.sum()**2/np.sum(wt*wt))));masses.append(marg*avg*avg)
    F0=float(np.sqrt(zw@np.array(masses)));Ftot=float(np.sqrt(np.mean(F*F)));frac=F0/max(Ftot,1e-30);out=dict(scope='true conditional slice residual empirical Bayes projection for frozen largest Gaussian direction; no population fee',seed=seed,n=n,proposals=pr,largest_reference_residual=float(np.sqrt(ev[-1])),F_RMS=Ftot,F0_RMS_diagnostic=F0,F0_fraction_diagnostic=frac,conditional_mass_on_interval=float(zw@np.array([r['weight']for r in rows])),nodes=rows,elapsed=time.time()-t)
    (here/f'quartic_dual_sliced_projection_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='nodes'},flush=True)
if __name__=='__main__':run23(int(os.environ.get('TIRG_SEED','202612270655')),int(os.environ.get('TIRG_N','128')))
