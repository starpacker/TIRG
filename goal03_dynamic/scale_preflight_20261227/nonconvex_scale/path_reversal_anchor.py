"""Continuous-reversal anchor inspired finite numerical pilot.
Stationary reversible passive MH path; reconstruct reverse proposal innovations;
actual zero-source active split passive-MH path on both directions. No continuum KL bound."""
from reversible_trapezoid_reference import *
from scipy.special import logsumexp
class RevCore(PassiveTrapReference):
    def external(self,X,z,u,cache=None):
        if cache is None:cache=self.props(X)
        p,j,D=cache;U=self.a*X+self.c*z
        Y=self.solve(U+self.beta*D,tol=1e-12);p1,j1,D1=self.props(Y)
        fX=X-self.beta*D;fY=Y-self.beta*D1;mY=self.a*Y+self.beta*D1;mX=self.a*X+self.beta*D
        reverse=(fX-mY)/self.c;forward=(fY-mX)/self.c
        lr=p-p1+j-j1+.5*np.sum(abs(forward)**2-abs(reverse)**2,axis=1)
        alpha=np.exp(np.minimum(0,lr));ok=u<alpha
        nextX=np.where(ok[:,None],Y,X);nextcache=(np.where(ok,p1,p),np.where(ok,j1,j),np.where(ok[:,None],D1,D))
        return nextX,nextcache,reverse,lr,ok
    def reversed_noise(self,X,Y,z,u,reverse,lr,ok,rng):
        n=len(X);zr=np.empty_like(z);ur=np.empty_like(u)
        zr[ok]=reverse[ok];ur[ok]=rng.random(ok.sum())*np.exp(np.minimum(0,-lr[ok]))
        pending=np.flatnonzero(~ok);attempts=0
        # Conditional proposal given rejection: reverse state is unchanged, sample from rejection event.
        while len(pending):
            zp=realnoise(rng,len(pending),self.N);up=rng.random(len(pending));_,_,_,_,accepted=self.external(Y[pending],zp,up)
            take=~accepted;zr[pending[take]]=zp[take];ur[pending[take]]=up[take];pending=pending[accepted];attempts+=len(zp)
        return zr,ur,attempts
def bound(muP,muQ):
    # pair means shape (batch,2,real dims), each whitened
    e=(muP[:,0]+muP[:,1]-muQ[:,0]-muQ[:,1])/2
    dp=(muP[:,0]-muP[:,1])/2;dq=(muQ[:,0]-muQ[:,1])/2
    u=np.stack([e+dp,e-dp],axis=1);v=np.stack([dq,-dq],axis=1)
    same=.5*np.sum(e*e+(dp-dq)**2,axis=1)
    # stable log M using signed logsumexp; no subtraction of huge raw exps
    uu=np.einsum('bix,bjx->bij',u,u).reshape(len(u),4)
    vv=np.einsum('bix,bjx->bij',v,v).reshape(len(u),4)
    uv=np.einsum('bix,bjx->bij',u,v).reshape(len(u),4)
    a=np.c_[uu-np.log(4),vv-np.log(4),uv-np.log(2)]
    lm,sg=logsumexp(a,axis=1,b=np.r_[np.ones(8),-np.ones(4)],return_sign=True)
    # near exact zero can be small negative from roundoff, diagnostic only
    logterm=np.where(sg>0,lm+.5*np.sum(dq*dq,axis=1),-np.inf)
    mix=np.logaddexp(0,logterm)
    R2=np.sum((e[:,:,None]*e[:,None,:]+dp[:,:,None]*dp[:,None,:]-dq[:,:,None]*dq[:,None,:])**2,axis=(1,2))
    return np.c_[np.minimum(same,mix),same,mix,np.sum(e*e,axis=1),R2,np.sum(dp*dp,axis=1),np.sum(dq*dq,axis=1)]
def run(seed=202612270606,n=8,h=.004,R=3,r=1.,burn=1.6,sample=.8):
    C=RevCore(R,r,h,0.,1.0);P=StrangChain(R,r,h);M=StrangChain(R,r,h);M.model.g=-M.model.g
    rng=np.random.default_rng(seed);start=time.time();passive=C.sample(rng,n);cache=C.props(passive)
    # entire reversible passive timeline; actual active starts from endpoints and has burn on both ends.
    total=round((2*burn+sample)/h)+4;X=[passive.copy()];zs=[];us=[];zrs=[];urs=[];reject=0;attempts=0
    for j in range(total):
        z=realnoise(rng,n,C.N);u=rng.random(n);Y,cache,rev,lr,ok=C.external(passive,z,u,cache)
        zr,ur,att=C.reversed_noise(passive,Y,z,u,rev,lr,ok,rng)
        # independent check reconstructed reverse transition at first and selected steps
        if j%100==0:
            xback,_,_,_,_=C.external(Y,zr,ur);assert np.max(abs(xback-passive))<1e-10
        reject+=int((~ok).sum());attempts+=att;zs.append(z);us.append(u);zrs.append(zr);urs.append(ur);X.append(Y.copy());passive=Y
        if (j+1)%250==0:print('ref',j+1,'reject',reject,'attempts',attempts,time.time()-start,flush=True)
    ix=[C.model.idx[k]for k in [(1,0,0),(1,1,0),(1,2,0)]];sigma=np.sqrt(np.array([.0007476619160650642,.00043839161449976796,.0002236587457687685]))
    def active(P,x,z,u):
        x=P.half(x);y,_,_,_,_=C.external(x,z,u);return P.half(y)
    movies=[]
    for reverse_time in [False,True]:
        v=[X[-1].copy(),X[-1].copy()]if reverse_time else [X[0].copy(),X[0].copy()];film=[np.stack([v[0][:,ix],v[1][:,ix]],axis=1)]
        zi=zrs[::-1]if reverse_time else zs;ui=urs[::-1]if reverse_time else us
        for j,(z,u) in enumerate(zip(zi,ui)):
            v=[active(A,x,z,u)for A,x in zip([P,M],v)]
            film.append(np.stack([v[0][:,ix],v[1][:,ix]],axis=1))
            if (j+1)%250==0:print('actual',reverse_time,j+1,time.time()-start,flush=True)
        movies.append(np.array(film)[::-1]if reverse_time else np.array(film))
    Pmovie,Qmovie=movies;rows=[]
    lo=round(burn/h);hi=total-round(burn/h)-4
    for j in range(lo,hi+1):
        def whiten(A):
            x=A[j:j+5]/sigma
            return np.concatenate([x.real,x.imag],axis=-1).transpose(1,2,0,3).reshape(n,2,-1)*np.sqrt(2)
        rows.append(bound(whiten(Pmovie),whiten(Qmovie)))
    A=np.array(rows);np.savez_compressed(here/f'reversal_anchor_{seed}.npz',rows=A)
    out=dict(scope='finite-burn original R3 passive stationary MH numerical reversal-anchor; active split of passive MH and physical ±g halfsteps, same source0; diagnostic only, no continuum, no physical KL certificate',seed=seed,n=n,h=h,R=R,burn=burn,sample=sample,ref_reject=reject,ref_acceptance=1-reject/(total*n),reverse_conditional_attempts=attempts,columns=['min_conditional_KL_upper','same_sign','mixture_log_upper','even_shift_difference_norm2','rank2_difference_norm2','contrast_P_norm2','contrast_Q_norm2'],mean=A.mean(axis=(0,1)).tolist(),quantiles=np.quantile(A.reshape(-1,7),[0,.05,.5,.95,1],axis=0).tolist(),per_chain_mean=A.mean(0).tolist(),elapsed=time.time()-start)
    (here/'path_reversal_anchor.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
