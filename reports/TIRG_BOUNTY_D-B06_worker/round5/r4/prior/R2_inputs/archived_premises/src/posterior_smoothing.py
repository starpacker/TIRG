import json, os, numpy as np
from parity_reference import P,C,d,gibbs,normal,mix_front,dot,k2,mask,W,freq
D=json.loads((P/os.environ.get('TIRG_POSTERIOR_CONFIG','CONFIG_POSTERIOR.json')).read_text())
B=C['half_burn_steps']; FR=np.arange(C['frames'])*C['frame_stride_steps']+B
T=FR[-1]; N=T+B
ix=(np.array([1,1,1]),np.array([0,1,2]),np.array([0,0,0]))
jx=((-ix[0])%k2.shape[0],(-ix[1])%k2.shape[1],ix[2])
def eval(X,eps,uniform,full_stats=False):
    sumS=sumV=revS=revV=0.
    b,f,H=mix_front(X)
    frames=[]
    for j in range(N):
        if j in FR:frames.append(X[(slice(None),*ix)])
        v=X+d*b+np.sqrt(2*d)*eps[j]
        bv,fv,Hv=mix_front(v)
        eta=v-X-d*b;etar=X-v-d*bv
        A=np.minimum(0,H-Hv+(-dot(etar,etar)+dot(eta,eta))/(4*d))
        take=uniform[j]<A
        sf=.5*dot(f,eta);vf=d/2*dot(f,f)
        if j<T:sumS+=sf;sumV+=vf
        if j>=B:
            revS+=np.where(take,.5*dot(fv,etar),sf)
            revV+=np.where(take,d/2*dot(fv,fv),vf)
        S=take[:,None,None,None]
        X=np.where(S,v,X);b=np.where(S,bv,b);f=np.where(S,fv,f);H=np.where(take,Hv,H)
    assert len(frames)==C['frames']
    if full_stats:return np.stack(frames,axis=1),(sumS,sumV,revS,revV)
    return np.stack(frames,axis=1),.5*((sumS**2-sumV)-(revS**2-revV))
def innovation_bridge(s):
    aft=1-d*freq[ix]
    Q=np.array([[np.sqrt(2*d)*aa**(max(0,int(t-j-1))) if t>j else 0. for j in range(N)] for aa in aft for t in FR]).reshape(3,len(FR),N)
    inv=np.linalg.inv(Q@Q.transpose(0,2,1)+s[:,None,None]*np.eye(len(FR))[None])
    weight=Q.transpose(0,2,1)@inv
    Cg=np.eye(N)[None]-weight@Q
    chol=np.linalg.cholesky(Cg)
    ref=aft[None,:]**FR[:,None]
    return Q,weight,chol,ref
def calc():
    rng=np.random.default_rng(D['seed'])
    xref,_=gibbs(rng,96)
    s=.01*np.mean(abs(xref[(slice(None),*ix)])**2,axis=0)
    G,Hg,Lg,Rg=innovation_bridge(s)
    keep={j:[] for j in D['record']}
    accept=[]; move_stats={}
    for q in range(0,D['outer_movies'],D['batch']):
        M=min(D['batch'],D['outer_movies']-q)
        X,_=gibbs(rng,M)
        z=np.array([normal(rng,M) for _ in range(N)])
        U=np.log(rng.uniform(size=(N,M)))
        film,w=eval(X,z,U)
        y=film+np.sqrt(s/2)*(rng.normal(size=film.shape)+1j*rng.normal(size=film.shape))
        ll=lambda p:-np.sum(abs(y-p)**2/s,axis=(1,2))
        orig=w.copy(); j0=ll(film)
        for j in range(D['moves']+1):
            if j in keep:keep[j].append(.5*(orig*w))
            if j==D['moves']:break
            move='hidden' if not D.get('full_moves') else rng.choice(['hidden','observed','uniform','initial'],p=[.55,.18,.12,.15])
            xx=X; prop=z; uu=U; corr=0.
            if move in ('hidden','observed'):
                rho=D['pCN_rho'] if move=='hidden' else .97
                pz=rho*z+np.sqrt(1-rho*rho)*np.array([normal(rng,M) for _ in range(N)])
                if move=='hidden':
                    prop=pz
                    prop[(slice(None),slice(None),*ix)]=z[(slice(None),slice(None),*ix)]
                    prop[(slice(None),slice(None),*jx)]=z[(slice(None),slice(None),*jx)]
                else:
                    prop=z.copy()
                    qz=pz[(slice(None),slice(None),*ix)]
                    if D.get('guided_observed'):
                        sig=normal_for_obs=np.array([normal(rng,M)[(slice(None),*ix)] for _ in range(N)])
                        mu0=X[(slice(None),*ix)]
                        R0=y-Rg[None]*mu0[:,None,:]
                        mg=np.einsum('cnt,btc->nbc',Hg,R0)
                        q0=z[(slice(None),slice(None),*ix)]
                        qz=mg+rho*(q0-mg)+np.sqrt(1-rho*rho)*np.einsum('cij,jbc->ibc',Lg,sig)
                        oldC=R0-np.einsum('ctn,nbc->btc',G,q0)
                        newC=R0-np.einsum('ctn,nbc->btc',G,qz)
                        corr=np.sum((abs(newC)**2-abs(oldC)**2)/s,axis=(1,2))
                    prop[(slice(None),slice(None),*ix)]=qz
                    prop[(slice(None),slice(None),*jx)]=qz.conj()
            elif move=='uniform':
                uu=np.log(np.maximum(np.finfo(float).tiny,(np.exp(U)+rng.uniform(-.2,.2,size=U.shape))%1))
            else:
                b,_,H=mix_front(X)
                xp=X+d*b+np.sqrt(2*d)*normal(rng,M)
                bp,_,Hp=mix_front(xp)
                ef=xp-X-d*b; er=X-xp-d*bp
                xi=np.log(rng.uniform(size=M))<np.minimum(0,H-Hp+(dot(ef,ef)-dot(er,er))/(4*d))
                xx=np.where(xi[:,None,None,None],xp,X)
            f,v=eval(xx,prop,uu)
            j1=ll(f); take=np.log(rng.uniform(size=M))<j1-j0+corr
            accept.extend(take.tolist())
            move_stats.setdefault(move,[]).extend(take.tolist())
            z=np.where(take[None,:,None,None,None],prop,z)
            X=np.where(take[:,None,None,None],xx,X); U=np.where(take[None,:],uu,U)
            j0=np.where(take,j1,j0);w=np.where(take,v,w)
    H={j:np.concatenate(v) for j,v in keep.items()}
    ans=[]
    for j,h in H.items():
        diff=H[0]-h
        ans.append(dict(steps=j,coefficient_upper_point=float(h.mean()),se=float(h.std(ddof=1)/np.sqrt(len(h))),drop_paired=float(diff.mean()),drop_paired_se=float(diff.std(ddof=1)/np.sqrt(len(h)))))
    return dict(summary=ans,posterior_acceptance=float(np.mean(accept)),per_move={k:float(np.mean(v)) for k,v in move_stats.items()},scope=D['scope'],confidence_bounded=False)
if __name__=='__main__':print(json.dumps(calc(),indent=2))
