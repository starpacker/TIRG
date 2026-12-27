"""Exact finite-drive static current curl identity, evaluated on existing unordered snapshots."""
from passive_gaussian_hodge_flux import *
def evaluate_curl(M,X,B,cam):
    ids=[M.idx[p]for p in CAM[cam]];rates=tuple(float(M.K[i]+M.m[0])for i in ids)
    z,b,dr,Ldr,J=parts(M,X,B,cam);x=to_real(X[:,ids])*np.sqrt(2);db=to_real(B[:,ids]+X[:,ids]*np.array(rates))*np.sqrt(2)
    s=np.repeat(np.sqrt(2)*S,2);Jx=J*s[None,:,None]/s[None,None,:]
    out=[]
    for fun,er in primal_gauge(cam,rates):
        data=np.stack([np.broadcast_to(q,(len(X),))for q in fun(*x.T)],axis=1)
        Sij=data[:,:36].reshape(len(X),6,6);g=data[:,36:].reshape(len(X),-1,6)
        curl=-np.einsum('nij,nij->n',Sij,Jx)
        # Gaussian gauge identity residual W1=-S (b-b0), current dot gradients zero.
        W=np.einsum('nij,nj->ni',-Sij,db)
        F=np.concatenate([W[:,None],g],axis=1);C=np.einsum('nki,nli->nkl',F,F)
        out.append((curl,C))
    return tuple(np.stack([v[k]for v in out],axis=1)for k in range(2))
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;tri=json.loads((HERE/f'R{R}_static_active_triad_hodge.json').read_text())['roots'];pr=json.loads(gzip.decompress((HERE/f'R{R}_static_neutral_skew_second_control.json.gz').read_bytes()))['results'] if (HERE/f'R{R}_static_neutral_skew_second_control.json.gz').exists() else None
    Q=[];pins=[]
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];ch=[]
        for c in range(N):
            X=snap[1,:,c,:];vv=[]
            for j in range(0,len(X),10):
                Y=X[j:j+10];B=drift(M,Y);vv.append([evaluate_curl(M,Y,B,cam)for cam in CAM])
            ch.append([np.concatenate([np.stack([x[k]for x in o])for o in vv],axis=1)for k in range(2)])
        Q.append([np.stack([c[k]for c in ch])for k in range(2)])
    out=[]
    for held in range(2):
        cp=Q[1-held][1].mean((0,2));c=Q[held][1].mean((0,2));curl=Q[held][0].mean((0,2))
        Jup=np.sqrt(np.mean(np.array(tri[held]['coarse_fine_chain_norm2'][1])[:,2]));rs=[]
        for cam in range(2):
            vals=[]
            for i in range(3):
                b=fit(cp[cam,i]);raw=np.sqrt(c[cam,i,0,0]);fitn=rms(c[cam,i],b)
                vals.append(dict(curl_point=float(curl[cam,i]),global_current_bound=float(Jup*fitn),raw_flux=float(raw),fit_flux=float(fitn),beta=b.tolist()))
            rs.append(vals)
        print(R,held,'A/B explicit curl and current residual bound', [[(q['curl_point'],q['global_current_bound'])for q in x]for x in rs],flush=True)
        out.append(dict(held=held,results=rs))
    (HERE/f'R{R}_static_actual_curl_gauge.json').write_text(json.dumps(dict(R=R,scope='exact finite-drive static score-free curl identity; existing unordered active snapshot plug-in, no new acquisition',raw_sha256=pins,roots=out),indent=2)+'\n')
if __name__=='__main__':
    import gzip
    for R in PARAM:main(R)
