"""Lag-one coupling gives invariant movie-functional estimates at fixed implicit time step.
No continuum, matched-scale or KL claim.
"""
from nonconvex_coupling import *
def feats(A,model,dt):
    # A=time,batch,mode, same stationary window function at each row.
    k=int(round(.004/dt));assert abs(k*dt-.004)<1e-12
    xi=[model.idx[z]for z in [(1,0,0),(1,1,0),(1,2,0),(-2,-1,0)]]
    x=A[::k][:5,...,xi];a,d,c,l=x[...,0],x[...,1],x[...,2],x[...,3]
    def edge(f,g):return np.mean((g[:-1]*f[1:]-f[:-1]*g[1:]).real,axis=0)
    Ares=edge(c,a*d.conj()**2)
    Btri=edge(a,d*l)
    noise=np.zeros(3) # stationary unequal-frame noise offsets are exact shift null; no camera KL
    power=edge(abs(a)**2,abs(d)**2)
    z=A[0,:,model.i0].real
    sh=np.flatnonzero(model.K==9);V=A[...,sh]
    corr=[]
    for lag in [0,.04,.08,.12,.2]:
        j=round(lag/dt);corr.append(np.mean((V[0].conj()*V[j]).real,axis=-1))
    return np.column_stack([z,z*z,*corr,Ares,power,Btri])
def runmovie(seed,n=8,r=-1.25,h=.004,max_time=7.,k_time=.8):
    C=Chain(r,h);rng=np.random.default_rng(seed);start=time.time()
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng)
    # Xs[j]=X_j; Ys[j]=Y_j; after i-th step pair X_i against Y_{i-1}
    Xs=[X0.copy(),X.copy()];Ys=[Y.copy()]
    tau=np.zeros(n,int);k=round(k_time/h);window=round(.2/h)+1
    for j in range(1,round(max_time/h)+1):
        eq=np.all(X==Y,axis=1);new=(tau==0)&eq;tau[new]=j
        if j>=k+window and np.all(tau>0) and j>=int(tau.max())+window:break
        if j%round(.5/h)==0:print(seed,j*h,int(np.count_nonzero(tau)),time.time()-start,flush=True)
        X,Y,met,dist=C.pair(X,Y,rng);Xs.append(X.copy());Ys.append(Y.copy())
    done=np.all(tau>0) and len(Xs)>=max(k,int(tau.max()))+window
    out=dict(scope='lag-one unbiased invariant static/movie-functional estimator for numerical implicit kernel, before continuum error; development only',seed=seed,n=n,h=h,r=r,completed=bool(done),tau_steps=tau.tolist(),elapsed=time.time()-start)
    if done:
        Xs=np.array(Xs);Ys=np.array(Ys)
        H=feats(Xs[k:k+window],C.model,h)
        for j in range(k+1,int(tau.max())):
            # contributions only from not-yet-met chains; after meeting future identical.
            diff=feats(Xs[j:j+window],C.model,h)-feats(Ys[j-1:j-1+window],C.model,h)
            H+=diff*(j<tau)[:,None]
        out.update(mean=H.mean(0).tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),moment_names=['zero','zero2','S1','C(.04)','C(.08)','C(.12)','C(.2)','Ares','A_pair','Btri'])
        np.savez_compressed(here/f'movie_functionals_{seed}.npz',H=H,tau=tau)
    print(json.dumps(out),flush=True);(here/'unbiased_movie_functionals.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':runmovie(202612270569,8,-1.25,.004,7.,.8)
