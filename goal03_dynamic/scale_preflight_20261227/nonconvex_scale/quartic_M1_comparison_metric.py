"""Wick covariance conversion of full first-passive M1 to true Gibbs comparison mass.
Floating reference operator norm only; interval coefficient/roundoff and higher remainder needed."""
from quartic_actual_M1_metric import *
from functools import lru_cache
def run22():
    t=time.time();files=sorted((here/'M1_metric_chunks').glob('r*_c*.npz'));assert len(files)>90
    mc=1.75;v=1/(K+mc);dv=v-1/q
    lowkeys=np.concatenate([np.load(p)['keys']for p in files if p.name[1]!='7']);assert len(lowkeys)==10557
    rr={int(k):i for i,k in enumerate(lowkeys)};C=np.zeros((len(rr),427));Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q);G7=np.zeros_like(Q)
    cache={};mults={}
    def orb(w):
       if w not in cache:
           o={tuple(sorted(g[list(w)]))for g in rots};a=min(o);k=int(pack(len(a),sum(j*N**(len(a)-i-1)for i,j in enumerate(a))));mults[k]=len(o)
           for u in o:cache[u]=k
       return cache[w]
    @lru_cache(maxsize=100000)
    def conv(w):
       if not w:return (((),1.),)
       i=w[0];r=w[1:];a=defaultdict(float)
       for z,c in conv(r):a[(i,)+z]+=c
       for j,k in enumerate(r):
          if i+k==N-1:
             for z,c in conv(r[:j]+r[j+1:]):a[z]+=dv[i]*c
       return tuple(a.items())
    n7=0
    for p in files:
       Z=np.load(p);key=Z['keys'];A=csr_matrix((Z['data'],Z['indices'],Z['indptr']),shape=tuple(Z['shape'])).toarray();W=[decode(k)for k in key]
       rank=len(W[0])
       if rank==7:
          wt=Z['weights']*np.array([np.prod(v[list(w)]*q[list(w)])for w in W]);F=np.sqrt(wt)[:,None]*(A@L);G7+=F.T@F;n7+=len(W)
       for j,w in enumerate(W):
          for u,c in conv(w):
             if rank==7 and len(u)==7:continue
             z=orb(u);C[rr[z]]+=c*A[j]
       if p.name.startswith('r7') and n7%40960==0:print('convert',n7,'elapsed',time.time()-t,flush=True)
    # All low orbit weights (number of representatives) exact combinatorial.
    wt=[]
    for k in lowkeys:
       w=decode(k);z=orb(w);assert z==k
       wt.append(np.prod(v[list(w)])*__import__('math').prod(factorial(n)for n in Counter(w).values())/mults[z])
    U=np.sqrt(wt)[:,None]*(C@L);G0=U.T@U;G=G7+G0
    out=dict(scope='auxiliary M1 exact-in-algebra covariance conversion to m1.75; numerical not certified',rank7_orbits=n7,low_orbits=len(rr),Gaussian_HS=float(np.sqrt(np.trace(G))),Gaussian_op=float(np.sqrt(np.linalg.eigvalsh((G+G.T)/2)[-1])),rank7_HS=float(np.sqrt(np.trace(G7))),lower_HS=float(np.sqrt(np.trace(G0))),mu_HS_fee_candidate=float(.508*np.sqrt(3.116814)*np.sqrt(np.trace(G))),mu_op_fee_candidate=float(.508*np.sqrt(3.116814)*np.sqrt(np.linalg.eigvalsh((G+G.T)/2)[-1])),elapsed=time.time()-t)
    (here/'quartic_M1_comparison_metric.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run22()
