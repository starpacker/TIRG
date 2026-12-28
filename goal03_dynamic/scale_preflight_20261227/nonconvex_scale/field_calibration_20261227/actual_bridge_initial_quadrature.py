"""Finite-old-static-marginal control for actual A bridge numerator.
Mathematical likelihood sampling of existing initial records, not physical acquisition."""
from actual_full_movie_shell_bridge_weights import *
from actual_bridge_shell_reference import fit_ref
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
def base_control(G,mu,cam,y,pre,X,B):
    ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.ar[ids],2);xn=to_real(X[:,ids]/S);db=to_real(B[:,ids]/S)+xn*a
    pp=[]
    for yy in (y,y[::-1]):
        _,_,end,_=sequences(yy[None],a);pp.append(prop(end,pre,a))
    v=np.stack([evalg(f,xn)[0][0]for f in pp],1)
    # Eρ H0 = Eρ δb dot ∫ ∇T0^s H0 ds + Eρ T0^S H0.
    # Exact stationarity of actual continuous L; use mathematical finite OU semigroup integration.
    Smax=1.;q,w=leggauss(64);t=Smax*(q+1)/2;wt=w*Smax/2
    cur=np.zeros(len(X))
    for t0,w0 in zip(t,wt):
        gf=evalg(prop(pp[0],t0,a),xn)[1][0];gr=evalg(prop(pp[1],t0,a),xn)[1][0]
        cur+=w0*np.einsum('ni,ni->n',gf-gr,db)
    tail=evalg(prop(pp[0],Smax,a),xn)[0][0]-evalg(prop(pp[1],Smax,a),xn)[0][0]
    return v,cur+tail
def run(R,cam,nmovie=1,nstrata=8,nrep=12,h=.001,pre=.04):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m
    ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.K[ids]+m,2);yn,lq,lp=math_nodes(a,8,202612290101+R);yn=yn[:nmovie];lq=lq[:nmovie]
    old=[];drs=[];pins=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];pins.append(rec['sha256']);X=np.concatenate([data[1,::4,c,:]for c in range(N)]);old.append(X)
        b=[]
        for i in range(0,len(X),8):
            z=drift(M,X[i:i+8]);z[:,M.i0]+=H0;b.append(z)
        drs.append(np.concatenate(b))
    refs=[]
    for k in range(2):
        ar,mm,shell=fit_ref(M,old[1-k],H0);GG=copy.copy(G);GG.ar=ar;refs.append((GG,mm))
    out=[]
    for iy,y in enumerate(yn):
        rr=[]
        for k,X in enumerate(old):
            GG,mm=refs[k];raw,ctrl=base_control(GG,mm,cam,y,pre,X,drs[k]);scale=np.exp(lp-lq[iy]);p0=raw*scale;ctrl*=scale;mf,mr=p0.mean(0);z=mf+mr
            prob=p0.sum(1);prob/=prob.sum();cdf=np.cumsum(prob)
            rng=np.random.default_rng(202612290123+R*1000+iy*100+k);u=(np.arange(nstrata)+rng.random(nstrata))/nstrata;idx=np.searchsorted(cdf,u);idx=np.minimum(idx,len(X)-1)
            rows=[]
            for i,ii in enumerate(idx):
                x=X[ii];rg=np.random.default_rng(202612292300+R*10000+iy*1000+k*100+i);W=bridge_pair(GG,mm,x,pre,h,cam,y,nrep,rg)
                zr=np.stack([action(M,GG,w,mm,H0,h)for w in W],1);rows.append(zr);print(R,iy,k,i,'old index',int(ii),'math log means',zr[-1].mean(1).tolist(),flush=True)
            zz=np.stack(rows);w=p0[idx]/p0[idx].sum(1)[:,None];res=[]
            for mesh,hh in enumerate((4*h,2*h,h)):
                L=np.exp(zz[:,mesh]);weighted=w[:,:,None]*L
                p_raw=z*weighted[:,0].mean();q_raw=z*weighted[:,1].mean();
                p=mf+z*np.mean(w[:,0,None]*(L[:,0]-1));q=mr+z*np.mean(w[:,1,None]*(L[:,1]-1))
                delta=z*(weighted[:,0]-weighted[:,1]);centered=z*(w[:,0,None]*(L[:,0]-1)-w[:,1,None]*(L[:,1]-1))
                n=nrep//2;anti=(centered[:,:n]+centered[:,n:])/2
                mc=float(np.sqrt(np.sum(anti.var(1,ddof=1)/n)/nstrata**2))
                # Between stratum sample variance is descriptive, not exact stratified SE (one randomized item per stratum).
                se=float(centered.mean(1).std(ddof=1)/np.sqrt(nstrata))
                res.append(dict(h=hh,p_raw=float(p_raw),q_raw=float(q_raw),delta_raw=float(p_raw-q_raw),p_control=float(p),q_control=float(q),delta_control=float(p-q),delta_stationarity_control=float(ctrl.mean()+centered.mean()),math_MC_SE=mc,stratum_SE_descriptive=se,ESS=np.mean(L.sum(2)**2/(L*L).sum(2),0).tolist()))
            rec=dict(root=SEEDS[R][k],sha=pins[k],empirical_records=len(X),mathematical_initial_indices=idx.tolist(),pi_ESS=float(1/(prob@prob)),p0_mean=mf,q0_mean=mr,p0_delta_direct=float(mf-mr),p0_delta_stationarity_control=float(ctrl.mean()),p0_delta_direct_chain_SE=float((p0[:,0]-p0[:,1]).reshape(N,-1).mean(1).std(ddof=1)/2),p0_delta_stationarity_chain_SE=float(ctrl.reshape(N,-1).mean(1).std(ddof=1)/2),mesh=res)
            print(R,iy,k,rec,flush=True);rr.append(rec)
        out.append(dict(node=iy,roots=rr))
    (HERE/f'R{R}_{cam}_actual_bridge_initial_quadrature.json').write_text(json.dumps(dict(R=R,cam=cam,scope='stratified finite-old-static empirical likelihood control; mathematical reference paths only, no strict physical population bound',nodes=out),indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
