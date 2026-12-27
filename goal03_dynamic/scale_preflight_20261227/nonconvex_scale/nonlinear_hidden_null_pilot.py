"""Actual passive weak-score movie diagnostics: time-shaped hidden translations
and polynomial multipliers. Every control has exact continuum conditional-null identity.
Numerical finite-step pilot; no weak physical coefficient or rigorous KL."""
from centered_weak_movie_pilot import *
def run(seed=202612270613,n=768,h=.001):
    t=time.time();rng=np.random.default_rng(seed);C=StrangChain(3,1.,h);W=FrozenMovie(C,.004)
    X,p=sample(rng,n);OUT=[];T=.016;steps=round(T/h);sub=round(.004/h)
    times=np.linspace(0,T,steps+1)
    # time-even low order f; all derivatives analytic
    f=np.stack([np.ones_like(times),np.cos(2*np.pi*times/T),np.cos(4*np.pi*times/T),((times-T/2)/T)**2],axis=1)
    fp=np.stack([np.zeros_like(times),-2*np.pi/T*np.sin(2*np.pi*times/T),-4*np.pi/T*np.sin(4*np.pi*times/T),2*(times-T/2)/T**2],axis=1)
    for X0 in np.array_split(X,n//64):
        a0=endpoint(X0,[]);N0=cheap(X0);Y=X0.copy();last=N0;Q=np.zeros((len(X0),2));ints=np.zeros((len(X0),4));trans=np.zeros_like(ints);db0=np.zeros_like(ints);film=[X0.copy()]
        for k in range(steps):
            prev=Y;Y=C.solve(C.mean_passive(Y)+C.c*realnoise(rng,len(Y),N),tol=1e-12);now=cheap(Y)
            b,d,b0,lb=last;bn,dn,b0n,lbn=now
            Q[:,0]+=dot((b+bn)/2,Y-prev);Q[:,1]+=(d+dn)*h/2
            ints+=(lb[:,None]*f[k]+lbn[:,None]*f[k+1])*h/2
            trans+=(Y[:,i0]-prev[:,i0]).real[:,None]*(fp[k]+fp[k+1])/2
            db0+=(b[:,i0].real[:,None]*fp[k]+bn[:,i0].real[:,None]*fp[k+1])*h/2
            last=now
            if (k+1)%sub==0:film.append(Y.copy())
        h0,dh0,e0,_=a0;hT,dhT,eT,_=endpoint(Y,[])
        D=h0-hT+Q[:,0];E=h0+hT-Q[:,1];S=e0-eT+D*E/2
        Uf=(N0[2][:,None]*f[0]+last[2][:,None]*f[-1]-ints-trans)/2
        Zf=dh0[:,None]*f[0]-dhT[:,None]*f[-1]+db0+D[:,None]*Uf
        # multipliers P even under inversion and time reversal; ∂_const P explicit.
        z=(X0[:,i0]+Y[:,i0]).real/2;dz=(X0[:,i0]-Y[:,i0]).real/2
        v=(np.sum(abs(X0)**2,axis=1)-X0[:,i0].real**2+np.sum(abs(Y)**2,axis=1)-Y[:,i0].real**2)/2
        v1=(np.sum(abs(X0[:,K==9])**2,axis=1)+np.sum(abs(Y[:,K==9])**2,axis=1))/2
        P=np.c_[z*z,z**4,dz*dz,v,v1,z*z*v,z*z*v1,v*v]
        DP=np.c_[2*z,4*z**3,z*0,z*0,z*0,2*z*v,2*z*v1,z*0]
        Zp=P*Zf[:,0,None]+D[:,None]*DP
        # independent detector realization same physical camera for every control
        Xfilm=np.array(film);eps=np.array([realnoise(rng,len(X0),N)for _ in range(5)])
        for key,sigma in [((1,0,0),.0007476619160650642),((1,1,0),.00043839161449976796),((1,2,0),.0002236587457687685)]:
            i=M.idx[key];j=N-1-i;Xfilm[...,i]+=np.sqrt(sigma)*eps[...,i];Xfilm[...,j]+=np.sqrt(sigma)*eps[...,j]
        A=W.poly(Xfilm,True)[:,0];OUT.append(np.c_[S,Zf,Zp,A])
    R=np.concatenate(OUT);k=n//3;out=[]
    for name,idx in [('constant',[1]),('time_shaped',list(range(1,5))),('nonlinear',list(range(1,13)))]:
        tr=R[:k];Te=R[k:];z=tr[:,idx];scale=np.sqrt(np.mean(z*z,axis=0));c,_,rank,_=lstsq(z/scale,-tr[:,0],cond=1e-8);c=c/scale
        S=Te[:,0];Z=Te[:,idx]@c;adj=S+Z;A=Te[:,-1];out.append(dict(name=name,rank=int(rank),coef=c.tolist(),raw_RMS=float(np.mean(S*S)**.5),adjusted_RMS=float(np.mean(adj*adj)**.5),raw_SD=sd(S),adjusted_SD=sd(adj),raw_witness=float(np.mean(S*A)),adjusted_witness=float(np.mean(adj*A)),null_witness=float(np.mean(Z*A)),null_witness_SE=sd(Z*A)/np.sqrt(len(A))))
    result=dict(scope='original R3 passive Gibbs starting state, finite numerical passive trajectory; explicit continuum conditional nulls evaluated numerically; no camera coefficient',seed=seed,n=n,training=k,held=n-k,proposals=p,h=h,T=T,results=out,elapsed=time.time()-t)
    (here/'nonlinear_hidden_null_pilot.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
    np.savez_compressed(here/f'nonlinear_hidden_null_{seed}.npz',rows=R)
if __name__=='__main__':run()
