"""Aggregate the complete auxiliary first nonlinear passive insertion M1.
Signed orbit coefficients before Gaussian covariance; no physical remainder claim."""
from quartic_actual_M1_assemble import *
from quartic_joint_first_error_operator import run as make0
from math import factorial
def run21():
    t=time.time();gfiles=sorted(root.glob('g[0-9][0-9][0-9].npz'));pfiles=sorted((here/'M1_Bpsi').glob('b*.npz'));expected=(len(np.load(here/'quartic_M1_psi1_keys.npy'))+255)//256
    if len(gfiles)!=89 or len(pfiles)!=expected:print('incomplete',len(gfiles),len(pfiles),expected,flush=True);return
    groups=[]
    for p in gfiles:
        with np.load(p)as Z:groups.append((pack(Z['CB_rank'],Z['CB_code']),sparse_group(Z,'CB'),Z['cols']))
    for p in pfiles:
        with np.load(p)as Z:groups.append((Z['keys'],csr_matrix((Z['data'],Z['indices'],Z['indptr']),shape=tuple(Z['shape'])),np.arange(427)))
    ws,A0,rot,L=make0(save=False);k0=codes_for(ws);index0={int(k):j for j,k in enumerate(k0)}
    ks=np.unique(np.concatenate([k for k,_,_ in groups]+[k0]));assert np.all(ks//SCALE%2==1)
    out=[];G0=np.zeros((427,427));G1=G0.copy();Gsum=G0.copy();chunks=here/'M1_metric_chunks';chunks.mkdir(exist_ok=True)
    for r in [1,3,5,7]:
       rk=ks[ks//SCALE==r];R0=np.zeros_like(G0);R1=R0.copy();RS=R0.copy();words=0
       for j in range(0,len(rk),4096):
          key=rk[j:j+4096];D=np.zeros((len(key),427));base=np.zeros_like(D)
          for k,M0,co in groups:
             lo,hi=np.searchsorted(k,[key[0],key[-1]],side='left');hi=np.searchsorted(k,key[-1],side='right')
             if lo==hi:continue
             sub=M0[lo:hi].tocoo();ix=np.searchsorted(key,k[lo:hi]);D[ix[sub.row],co[sub.col]]+=sub.data
          for i,k in enumerate(key):
             if k in index0:base[i]=A0[index0[k]]
          W=np.array([decode(k)for k in key],int);g=np.sort(rot[:,W],axis=-1);e=g@(np.int64(N)**np.arange(r-1,-1,-1,dtype=np.int64));e.sort(axis=0);mult=1+np.sum(e[1:]!=e[:-1],axis=0)
          wt=np.array([np.prod(1/q[w])*__import__('math').prod(factorial(n)for n in Counter(w).values())/m for w,m in zip(W,mult)])
          Z=np.sqrt(wt)[:,None]*(D@L);U=np.sqrt(wt)[:,None]*(base@L);V=Z+U
          R1+=Z.T@Z;R0+=U.T@U;RS+=V.T@V;words+=len(key)
          # sparse combined natural coefficients, for independent audit/conversion
          C=csr_matrix(D);C.eliminate_zeros();np.savez_compressed(chunks/f'r{r}_c{j:06d}.npz',keys=key,data=C.data,indices=C.indices,indptr=C.indptr,shape=C.shape,weights=wt)
          if j%40960==0:print('metric rank',r,'rows',j+len(key),len(rk),'elapsed',time.time()-t,flush=True)
       G0+=R0;G1+=R1;Gsum+=RS
       def norms(a):return dict(HS=float(np.sqrt(max(np.trace(a),0))),op=float(np.sqrt(max(np.linalg.eigvalsh((a+a.T)/2)[-1],0))))
       out.append(dict(rank=r,orbits=words,M0=norms(R0),M1=norms(R1),combined=norms(RS)))
    result=dict(scope='auxiliary exact-in-algebra first-passive active mixed conditional and stationary resolvent; neither physical operator nor remainder',groups=len(gfiles),Bpsi_chunks=len(pfiles),ranks=out,M0=norms(G0),M1=norms(G1),M0_plus_M1=norms(Gsum),cross_HS_inner=float((np.trace(Gsum)-np.trace(G0)-np.trace(G1))/2),elapsed=time.time()-t)
    (here/'quartic_actual_M1_metric.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(here/'quartic_actual_M1_metric_gram.npz',M0=G0,M1=G1,combined=Gsum);print(result,flush=True)
if __name__=='__main__':run21()
