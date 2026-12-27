"""Camera-invisible affine reflection of actual stationary reversed path.
Audit exact drift-divergence time contribution using old authorized static data only.
Endpoint KL unknown; no claim of an observation upper."""
from actual_full_field_bidual_product import *
def run(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0)
    s=-(1-2*(M.keys[:,0]%2));assert np.all(s[[M.idx[p]for p in CAM['A']]]==1);assert not np.all(s[[M.idx[p]for p in CAM['B']]]==1)
    def transform(X,center):
        Y=X.copy();Y[:,M.i0]-=center;Y*=s;Y[:,M.i0]+=center;return Y
    out=[]
    for k,seed in enumerate(SEEDS[R]):
        f=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];snap=np.load(f)['snapshots'];rows=[]
        for c in range(N):
            X=snap[1,::4,c,:];vs=[]
            for i in range(0,len(X),6):
                x=X[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;b=P+act
                cand=[]
                for center in (0.,mu):
                    y=transform(x,center);pr,ar=decompose(M,y,drift(M,y));pr[:,M.i0]+=H0;pr*=s;ar*=s
                    assert np.max(abs(ar+act))<1e-7;assert np.max(abs(transform(y,center)-x))<1e-12
                    br=pr+ar;div=-np.sum(M.K+float(M.rs[0]))-M.u*M.N*np.sum(abs(y)**2,1)/2
                    raw=np.sum(abs(b+br)**2,1)/4+div
                    # E L U_R =0, true passive potential transformed by constant orthogonal involution.
                    # Exact expectation reduces to explicit covariance with no large drift-divergence cancellation.
                    ctl=np.sum(abs(P-pr)**2,1)/4-np.sum((act*pr.conj()).real,1)
                    even=np.sum(abs(P-pr)**2,1)/4
                    cand.append(np.stack([raw,ctl,even,-np.sum((act*pr.conj()).real,1)],1))
                rows.append(np.stack(cand,1))
        z=np.concatenate(rows);res=dict(root=seed,sha=rec['sha256'],samples=len(z),centers=[0.,mu],mean=z.mean(0).tolist(),SE=(z.reshape(N,-1,2,4).mean(1).std(0,ddof=1)/np.sqrt(N)).tolist(),four_gap_mu_nats=(z.mean(0)[:,1]*4*H*1e6).tolist())
        print(R,k,res,flush=True);out.append(res)
    (HERE/f'R{R}_actual_A_hidden_reflection_path_price.json').write_text(json.dumps(dict(R=R,H=H0,scope='actual stationary movie A-invisible orthogonal involution path time price, endpoint KL remains unknown; nominal old static plug-in',roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in (3,4,5):run(R)
