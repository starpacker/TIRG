"""Actual fixed-kernel stationary movie witness variance preflight.
Spatial cubic group averaging is an estimator of the fixed witness mean,
NOT an enlarged camera, and never substitutes for fixed-camera witness variance."""
from nonconvex_coupling import *
from itertools import permutations,product
def group_orbit(model):
    ks=np.array([[1,0,0],[1,1,0],[1,2,0],[-2,-1,0]],int)
    # Group includes every signed permutation of coordinates, all preserved by actual spherical cutoff and drift.
    arr=[]
    for p in permutations(range(3)):
        for s in product([-1,1],repeat=3):
            arr.append([model.idx[tuple(k)]for k in ks[:,p]*np.array(s)])
    original=[model.idx[tuple(k)]for k in ks]
    assert original in arr and len({tuple(x)for x in arr})==24
    return np.array(arr),np.array(original)
def features(A,model,dt):
    orbit,original=group_orbit(model);ix=np.r_[original[None],orbit]
    # A=time,batch,mode; physical frame interval .008, 5 frames; diagnostic not matched tau
    stride=round(.008/dt);X=A[:5*stride:stride,:,ix];a,b,c,l=np.moveaxis(X,-1,0)
    def edge(f,g):return np.mean((g[:-1]*f[1:]-f[:-1]*g[1:]).real,axis=0)
    # real raw stationary power/triad witnesses; measurement noise excluded for mean only
    v=np.stack([edge(c,a*b.conj()**2),edge(abs(a)**2,abs(b)**2),edge(abs(b)**2,abs(c)**2),edge(a,b*l)],axis=-1)
    sh=np.flatnonzero(model.K==9);X=A[...,sh]
    acf=np.stack([np.mean((X[0].conj()*X[round(t/dt)]).real,axis=1)for t in [0,.04,.08,.12,.20]],axis=1)
    return np.c_[v[:,0],v[:,1:].mean(axis=1),acf]
def run(seed=202612270575,n=16,h=.008,r=-1.25,kt=1.2,mt=4.0):
    C=Chain(r,h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h);window=round(.2/h)+1
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);Xs=[X0.copy(),X.copy()];Ys=[Y.copy()]
    tau=np.zeros(n,int)
    for j in range(1,round((mt+10)/h)+1):
        tau[(tau==0)&np.all(X==Y,axis=1)]=j
        if np.all(tau>0) and j>=max(m,int(tau.max()))+window:break
        if np.all(tau>0):X=C.prop(X,rng);Y=X.copy()
        else:X,Y,met,dist=C.pair(X,Y,rng)
        Xs.append(X.copy());Ys.append(Y.copy())
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau),time.time()-start,flush=True)
    assert np.all(tau>0) and j>=max(m,int(tau.max()))+window
    Xs=np.array(Xs);Ys=np.array(Ys);base=np.zeros((n,13));corr=base.copy()
    for j in range(k,max(m+1,int(tau.max()))):
        if j<=m:base+=features(Xs[j:j+window],C.model,h)/(m-k+1)
        if j>k and j<int(tau.max()):
            diff=features(Xs[j:j+window],C.model,h)-features(Ys[j-1:j-1+window],C.model,h)
            corr+=min(1,(j-k)/(m-k+1))*diff
    H=base+corr;np.savez_compressed(here/f'orbit_movies_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    mean=H.mean(0);se=H.std(0,ddof=1)/np.sqrt(n)
    out=dict(scope='fixed implicit invariant movie mean pilot; 48 group rotations estimate fixed-witness mean, never use orbit average as camera observation or variance; diagnostic nonmatched frames',seed=seed,n=n,h=h,frame=.008,tau=tau.tolist(),mean=mean.tolist(),SE=se.tolist(),variance_gain=((se[:4]/se[4:8])**2).tolist(),acf_norm=(mean[8:]/mean[8]).tolist(),elapsed=time.time()-start)
    (here/'orbit_movie_calibration.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
