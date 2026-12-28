"""Exact marginal Gaussian bridge couplings: same time, film reversal, A-invisible reflection×reversal.
Mathematical reference only, no actual physical trajectory propagation or new acquisition."""
from actual_full_movie_shell_bridge_weights import *
from actual_bridge_initial_quadrature import base_control
from scipy.linalg import eigh
def coupling_pack(G,cam,h,pre):
    ts=np.arange(1,round((pre+4*GAP)/h)+1)*h;n=len(ts);ss=pre+GAP*np.arange(5);ids=[G.idx[p]for p in CAM[cam]]
    # Only permute actual film interval; prepend remains aligned with initial state.
    perm=np.arange(n);lo=round(pre/h)-1;perm[lo:]=perm[lo:][::-1]
    J=np.eye(n)[perm];assert np.allclose(J@J,np.eye(n))
    modes={}
    for p,a in enumerate(G.ar):
        ca=next((i for i,k in enumerate(ids)if p==k or p==G.N-1-k),-1)
        key=(float(a),ca);modes.setdefault(key,[]).append(p)
    packs=[];max_cov_err=0.
    for (a,ca),inds in modes.items():
        v=1/a;C=v*(np.exp(-a*abs(ts[:,None]-ts[None]))-np.exp(-a*(ts[:,None]+ts[None])))
        if ca>=0:
            D0=v*(np.exp(-a*abs(ss[:,None]-ss[None]))-np.exp(-a*(ss[:,None]+ss[None])))+2*S[ca]**2*NV[2*ca]*np.eye(5)
            C0=v*(np.exp(-a*abs(ts[:,None]-ss[None]))-np.exp(-a*(ts[:,None]+ss[None])));C-=C0@np.linalg.solve(D0,C0.T)
        ev,V=eigh(C);assert ev.min()>0
        S0=(V*np.sqrt(ev))@V.T
        # symmetric involution J; minimizer orthogonal polar factor of S0 J S0.
        ee,UU=eigh(S0@J@S0);O=(UU*np.sign(ee))@UU.T;SR=S0@O
        err=np.max(abs(SR@SR.T-C));max_cov_err=max(max_cov_err,float(err));assert err<1e-10
        old=np.trace((S0-J@S0)@(S0-J@S0).T);new=np.trace((SR-J@S0)@(SR-J@S0).T)
        packs.append((np.array(inds),S0,SR,float(old),float(new)))
    return ts,packs,max_cov_err

def means(G,mu,x,cam,y,h,pre,ts):
    ids=np.array([G.idx[p]for p in CAM[cam]]);neg=G.N-1-ids;ar=G.ar;a=np.repeat(ar[ids],2);xn=to_real(x[None,ids]/S)[0]
    mean=np.broadcast_to(x,(len(ts)+1,G.N)).copy();mean[:,G.i0]-=mu;mean*=np.exp(-np.r_[0,ts][:,None]*ar);mean[:,G.i0]+=mu
    for k,t in enumerate(ts,1):
        e,K,v,Et=cond_pre(a,t,pre);m=Et*xn+np.sum(K*(y.T-e*xn[:,None]),1);mean[k,ids]=(m[0::2]+1j*m[1::2])*S;mean[k,neg]=mean[k,ids].conj()
    return mean

def coupling_paths(G,mu,x,cam,y,nrep,h,pre,pack,rng):
    ts,packs,_=pack;n=len(ts);a=np.stack([realnoise(rng,nrep//2,G.N)for _ in range(n)]);a=np.concatenate([a,-a],1)
    z=np.empty_like(a);zr=np.empty_like(a)
    for inds,S0,SR,_,_ in packs:
        z[:,:,inds]=np.einsum('ts,sni->tni',S0,a[:,:,inds]);zr[:,:,inds]=np.einsum('ts,sni->tni',SR,a[:,:,inds])
    z=np.concatenate([np.zeros((1,nrep,G.N),complex),z]);zr=np.concatenate([np.zeros((1,nrep,G.N),complex),zr]);s=-(1-2*(G.keys[:,0]%2));assert np.all(s[[G.idx[p]for p in CAM[cam]]]==1)
    m0=means(G,mu,x,cam,y,h,pre,ts);m1=means(G,mu,x,cam,y[::-1],h,pre,ts)
    return [m0[:,None]+z,m1[:,None]+z,m1[:,None]+zr,m1[:,None]+zr*s]

def run(R,cam,nrep=16,h=.001,pre=.04):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;ids=[G.idx[p]for p in CAM[cam]];a0=np.repeat(G.K[ids]+m,2);yn,lq,lp=math_nodes(a0,8,202612290101+R);y=yn[0]
    old=[];train=[];pins=[]
    for seed in SEEDS[R]:
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];snap=np.load(path)['snapshots'];pins.append(rec['sha256']);old.append(snap[1,snap.shape[1]//2,:2]);train.append(np.concatenate([snap[1,::4,c,:]for c in range(N)]))
    out=[]
    for k,X in enumerate(old):
        ar,mm,shell=fit_ref(M,train[1-k],H0);GG=copy.copy(G);GG.ar=ar;a=np.repeat(ar[ids],2);Xn=to_real(X[:,ids]/S);pref=[]
        for yy in (y,y[::-1]):
            _,_,end,_=sequences(yy[None],a);pref.append(evalg(prop(end,pre,a),Xn)[0][0]*np.exp(lp-lq[0]))
        pref=np.array(pref).T;pack=coupling_pack(GG,cam,h,pre);print(R,k,'cov error',pack[2],flush=True);rows=[]
        for i,x in enumerate(X):
            rng=np.random.default_rng(202612291006+1000*k+i);paths=coupling_paths(GG,mm,x,cam,y,nrep,h,pre,pack,rng)
            Z=np.stack([action(M,GG,w,mm,H0,h)for w in paths],1);rows.append(Z);print(R,k,i,'delta log SD',np.std(Z[-1,1:]-Z[-1,0],1).tolist(),flush=True)
        Z=np.stack(rows);res=[]
        for j,lab in enumerate(('same','time_reversal','A_reflection_time_reversal'),1):
            f=np.exp(Z[:,:,0])*pref[:,None,0,None];r=np.exp(Z[:,:,j])*pref[:,None,1,None];d=f-r;n=nrep//2
            da=(d[:,:,:n]+d[:,:,n:])/2
            lev=[]
            for i,hh in enumerate((4*h,2*h,h)):
                mc=float(np.sqrt(np.sum(da[:,i].var(1,ddof=1)/n)/len(X)**2));lev.append(dict(h=hh,delta=float(d[:,i].mean()),MC_SE=mc,log_delta_SD=float(np.std(Z[:,i,j]-Z[:,i,0])),paired_weight_SD=float(d[:,i].std()),forward_ratio=float(f[:,i].mean()),reverse_ratio=float(r[:,i].mean())))
            res.append(dict(coupling=lab,levels=lev))
        print(R,k,res,flush=True);out.append(dict(held=k,sha=pins[k],cov_max_error=pack[2],results=res,log_action=Z.tolist()))
    (HERE/f'R{R}_{cam}_actual_bridge_reversal_coupling.json').write_text(json.dumps(dict(R=R,cam=cam,scope='exact marginal conditional Gaussian reference coupling only; old unobserved static initial records, no new actual paths',roots=out),indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
