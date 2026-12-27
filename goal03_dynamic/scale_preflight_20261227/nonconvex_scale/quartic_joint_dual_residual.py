"""Static joint dual Poisson residual preflight on exact independent physical Gibbs draws.
Reference polynomial only: dynamic replacement and population moment fee still open."""
from quartic_joint_first_error_operator import *
from fixed_witness_wick_resolvent import raw_wick
from passive_mehler_hodge import Mehler
from scipy.sparse import csr_matrix
def run2(seed=202612270655,n=64):
    t=time.time();ws,A,rot,L=run()
    raw={};W=A@L
    for i,w in enumerate(ws):
        for u,v in raw_wick(w).items():
            if not u:continue
            if u not in raw:raw[u]=np.zeros(W.shape[1])
            raw[u]+=v*W[i]/sum(q[k]for k in w)
    ww=sorted(raw,key=lambda w:(len(w),w));P=np.array([raw[w]for w in ww])
    def evaluate(X,dirs):
        n=len(X);out=np.zeros((len(dirs),n,len(ww)))
        for rank in [1,3,5]:
            ids=np.array([j for j,w in enumerate(ww)if len(w)==rank]);w=np.array([ww[j]for j in ids])
            for start in range(0,len(w),128):
                i=ids[start:start+128];v=w[start:start+128];z=np.zeros((len(dirs),n,len(v)))
                for g in rot:
                    idx=g[v];F=X[:,idx];prod=[np.prod(F[:,:,[k for k in range(rank)if k!=j]],axis=-1) for j in range(rank)]
                    for k,V in enumerate(dirs):
                        VV=V[:,idx]
                        d=sum(VV[:,:,j]*prod[j]for j in range(rank))
                        z[k]+=d.real/len(rot)
                out[:,:,i]=z
        return out@P
    rng=np.random.default_rng(seed);X,pr=sample(rng,n);C=D(X);M0=Mehler(3.5);R1=-M0.F1C(X,8)
    a,b=evaluate(X,[C,R1])
    # not independent certified moment errors, use uncentered empirical spectral fee.
    nm=lambda u:float(np.linalg.norm(u)/np.sqrt(len(u)))
    op=lambda u:float(np.linalg.svd(u,compute_uv=False)[0]/np.sqrt(len(u)))
    mu=b.mean(0);err=b-mu
    out=dict(scope='joint reference M0 dual Poisson physical static residual diagnostic, no population certificate',seed=seed,n=n,proposals=pr,raw_words=len(ww),Cgradchi_HS=nm(a),Cgradchi_op=op(a),Cgradchi_508_fee=.508*op(a),R1gradchi_mean_norm=float(np.linalg.norm(mu)),R1gradchi_metric_SE=nm(err)/np.sqrt(n-1),elapsed=time.time()-t)
    (here/'quartic_joint_dual_residual.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'quartic_joint_dual_residual_{seed}.npz',Cgradchi=a,R1gradchi=b);print(out,flush=True)
if __name__=='__main__':run2()
