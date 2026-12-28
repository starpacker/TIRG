"""Jeffreys upper hierarchy by mathematically mixing coupled conditional reference bridges.
Evaluation on old finite-static initial pilot and fixed mathematical y nodes; not strict population or full integral."""
from actual_full_movie_shell_bridge_weights import *

def ladder(F,R):
    # F,R shape (replica). Paired antithetic blocks; exact marg expectation preserved for any block size.
    n=len(F)//2;fa=(F[:n]+F[n:])/2;ra=(R[:n]+R[n:])/2
    rows=[]
    k=1
    while k<=n and n%k==0:
        p=fa.reshape(-1,k).mean(1);q=ra.reshape(-1,k).mean(1);log=np.log(p)-np.log(q)
        price=.5*(p-q)*log;quad=.25*(p+q)*log*log
        assert np.all(price>=-1e-14) and np.all(price<=quad+1e-12)
        rows.append(dict(antithetic_pair_blocks=k,replicas=2*k,pointwise_joint_Jeffreys_price=float(price.mean()),log_square_envelope=float(quad.mean()),block_price_SE=float(price.std(ddof=1)/np.sqrt(len(price)))if len(price)>1 else None))
        k*=2
    return rows

def main(R,cam):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.K[ids]+m,2);yn,lq,lp=math_nodes(a,8,202612290101+R)
    old=[];train=[]
    for seed in SEEDS[R]:
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';data=np.load(path)['snapshots'];old.append(data[1,data.shape[1]//2,:,:]);train.append(np.concatenate([data[1,::4,c,:]for c in range(N)]))
    allrows=[]
    for fname,shell in [(f'R{R}_{cam}_actual_full_movie_bridge_weights.json',False),(f'R{R}_{cam}_actual_full_movie_shell_bridge_weights.json',True)]:
        d=json.load(open(HERE/fname));pre=d['pre'];rows=[]
        for iy,n in enumerate(d['nodes']):
            logw=np.array(n['log_weight'])[:,-1];nrep=logw.shape[-1]
            rr=[]
            for k,X in enumerate(old):
                aa=np.repeat(fit_ref(M,train[1-k],H0)[0][ids],2)if shell else a;xn=to_real(X[:,ids]/S);pref=[]
                for y in (yn[iy],yn[iy,::-1]):
                    _,_,end,_=sequences(y[None],aa);pref.append(evalg(prop(end,pre,aa),xn)[0][0]*np.exp(lp-lq[iy]))
                pref=np.stack(pref,1)
                Z=np.exp(logw[k*4:k*4+4])*pref[:,:,None];p=Z[:,0].mean(0);q=Z[:,1].mean(0)
                # If keep initial record label, further latent KL price; integrate it analytically to reduce.
                px=0.5*(Z[:,0]-Z[:,1])*(np.log(Z[:,0])-np.log(Z[:,1]))
                vals=ladder(p,q);rr.append(dict(root=SEEDS[R][k],price_keep_x=float(px.mean()),ladder=vals,delta=float(p.mean()-q.mean())))
            rows.append(dict(node=iy,roots=rr))
        allrows.append(dict(reference='shell'if shell else 'Hartree',nodes=rows))
    out=dict(R=R,cam=cam,scope='pointwise Jeffreys price on mathematical nodes, empirical static and nested path sample nominal; exact data processing ladder structural only',results=allrows)
    (HERE/f'R{R}_{cam}_actual_bridge_jeffreys_ladder.json').write_text(json.dumps(out,indent=2)+'\n')
    for a0 in allrows:
      for n in a0['nodes']:
       print(a0['reference'],n['node'],[(z['price_keep_x'],[x['pointwise_joint_Jeffreys_price']for x in z['ladder']])for z in n['roots']],flush=True)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])
