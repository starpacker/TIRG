"""Apply both mixed-cross and first-skew Poisson controls to identical physical replay.
No additional physical acquisition; actual trial error remains unpriced."""
from quartic_cross_conditional_full import *
from physical_quartic_batch_tangent import sample,D,realnoise
from scipy.sparse import csr_matrix
def run():
    t=time.time();F=FullCross();here=Path(__file__).resolve().parent
    reps={};mapping=[]
    # Cache canonical orbit of each raw word; avoid 48 full sparse matrix evaluations.
    cache={}
    for w in F.ws:
        if w not in cache:
            orbit={tuple(sorted(g[list(w)]))for g in F.rot};a=min(orbit)
            for u in orbit:cache[u]=a
        a=cache[w]
        if a not in reps:reps[a]=len(reps)
        mapping.append(reps[a])
    wlist=list(reps);A=csr_matrix((np.ones(len(mapping)),(mapping,np.arange(len(mapping)))),shape=(len(wlist),len(mapping)))
    P=A@F.P
    print('orbit words',len(wlist),'matrix nnz',P.nnz,'elapsed',time.time()-t,flush=True)
    rng=np.random.default_rng(202612270654);X,pr=sample(rng,16);C=D(X)
    vals=np.zeros((len(X),len(wlist)))
    for rank in [2,4,6]:
        ids=np.array([j for j,w in enumerate(wlist)if len(w)==rank]);W=np.array([wlist[j]for j in ids])
        for start in range(0,len(ids),128):
            ii=ids[start:start+128];w=W[start:start+128];z=np.zeros((len(X),len(ii)))
            for g in F.rot:
                idx=g[w];xx=X[:,idx];cc=C[:,idx];v=np.zeros(xx.shape[:2],complex)
                for l in range(rank):v+=cc[:,:,l]*np.prod(xx[:,:,[j for j in range(rank)if j!=l]],axis=-1)
                z+=v.real/48
            vals[:,ii]=z
    static=vals@P+F.const
    old=np.load(here/'physical_quartic_adjoint_skew_control_202612270654.npz')['rows'];ga=np.load(here/'quartic_gaussian_cross_replay_202612270654.npz')['rows'];Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q)
    newcross=old[:,:,:,7]-ga+2*static[None];total=old[:,:,:,8]+newcross
    rows=[]
    for l in range(2):
        for name,v in [('old_h_control',old[l,:,:,8]),('old_cross',old[l,:,:,7]),('gaussian_cross',ga[l]),('cross_path_residual',old[l,:,:,7]-ga[l]),('cross_static',2*static),('new_cross',newcross[l]),('old_total',old[l,:,:,9]),('new_total',total[l])]:
            z=v@L;m=z.mean(0);var=z.var(0,ddof=1).sum()
            rows.append(dict(level=l,method=name,metric_SD=float(np.sqrt(var)),metric_SE=float(np.sqrt(var/len(X))),mean_norm=float(np.linalg.norm(m)),mean_norm2_debiased=float(np.dot(m,m)-var/len(X))))
    d=(total[1]-total[0])@L
    r=dict(scope='same actual old-trial adjoint tangent replay with shared Gaussian mixed Poisson control; formal stationary identity exact, trial and finite path grid unpriced',seed=202612270654,n=len(X),proposals=pr,orbit_words=len(wlist),rows=rows,grid_delta_norm=float(np.linalg.norm(d.mean(0))),grid_delta_metric_SE=float(np.sqrt(d.var(0,ddof=1).sum()/len(X))),elapsed=time.time()-t)
    (here/'quartic_cross_orbit_replay.json').write_text(json.dumps(r,indent=2)+'\n');np.savez_compressed(here/'quartic_cross_orbit_replay_202612270654.npz',newcross=newcross,total=total,static=static);print(r,flush=True)
if __name__=='__main__':run()
