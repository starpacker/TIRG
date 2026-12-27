"""Assemble streamed conditional first-passive insertion and stationary cross resolvent.
Auxiliary orbit representation only; true nonlinear remainder still required."""
from quartic_actual_M1_stream import *
from physical_quartic_batch_tangent import Basis
from scipy.sparse import coo_matrix,vstack,load_npz
from functools import lru_cache
SCALE=10**15 # base 123^7 < 10^15
def pack(r,c):return np.asarray(r,dtype=np.int64)*SCALE+np.asarray(c,dtype=np.int64)
def decode(x):
    n,c=divmod(int(x),SCALE);w=[]
    for _ in range(n):c,k=divmod(c,N);w.append(k)
    return tuple(w[::-1])
def codes_for(words):
    ranks=[];codes=np.empty(len(words),dtype=np.int64);groups=defaultdict(list)
    for i,w in enumerate(words):groups[len(w)].append((i,w))
    for r,p in groups.items():
        for j in range(0,len(p),512):
            a=p[j:j+512];xx=np.array([w for _,w in a],int).reshape(len(a),r);codes[[i for i,w in a]]=pack(r,canonical(xx))
    return codes
def sparse_group(Z,label):
    return csr_matrix((Z[label+'_data'],Z[label+'_indices'],Z[label+'_indptr']),shape=tuple(Z[label+'_shape']))
def aggregate(label,files,extras=[]):
    ks=[]
    for p in files:
        with np.load(p)as Z:ks.append(pack(Z[label+'_rank'],Z[label+'_code']))
    for k,Z,cols in extras:ks.append(k)
    allk=np.unique(np.concatenate(ks));Is=[];Js=[];Vs=[]
    for p,k in zip(files,ks):
        with np.load(p)as Z:
            A=sparse_group(Z,label).tocoo();Is.append(np.searchsorted(allk,k)[A.row]);Js.append(Z['cols'][A.col]);Vs.append(A.data)
    for k,A,cols in extras:
        A=A.tocoo();Is.append(np.searchsorted(allk,k)[A.row]);Js.append(np.asarray(cols)[A.col]);Vs.append(A.data)
    M0=csr_matrix((np.concatenate(Vs),(np.concatenate(Is),np.concatenate(Js))),shape=(len(allk),427));M0.eliminate_zeros()
    return allk,M0
def psi0_C():
    B=Basis();p=defaultdict(list)
    for j,w in enumerate(B.W):
        ks=tuple(sorted(M.idx[tuple(k)]for k in w));p[ks].append((j,B.psicoef[j]))
    pp={}
    for w,jj in p.items():
        c=Cpass(w,6);words=[u for u,v in c];code=codes_for(words)
        for z,(u,v)in zip(code,c):
            for j,c0 in jj:pp[z,j]=pp.get((z,j),0.)+v*c0
    keys=np.array(sorted({k for k,j in pp}),dtype=np.int64);r={k:i for i,k in enumerate(keys)}
    return keys,csr_matrix(([v for v in pp.values()],([r[k]for k,j in pp],[j for k,j in pp])),shape=(len(keys),427)),list(range(427))
def run18(only_even=True):
    t=time.time();files=sorted(root.glob('g[0-9][0-9][0-9].npz'));n=len(cgroups())
    if len(files)!=n:print('not all groups',len(files),n,flush=True);return
    ks,U=aggregate('C',files,[psi0_C()]);constant=U[0].toarray()[0]if ks[0]==0 else np.zeros(427)
    # stationary conditional centering must cancel at first order by passive reversibility
    keep=ks!=0;ks=ks[keep];U=U[keep]
    rates=np.array([sum(q[i]for i in decode(x))for x in ks]);P=csr_matrix(U.multiply((1/rates)[:,None]))
    np.save(here/'quartic_M1_psi1_keys.npy',ks);save_npz(here/'quartic_M1_psi1.npz',P)
    out=dict(scope='auxiliary first passive conditional and stationary resolvent, not physical M',n_groups=len(files),even_orbits=len(ks),even_nnz=P.nnz,constant_max=float(np.max(abs(constant))),constant_norm=float(np.linalg.norm(constant)),elapsed=time.time()-t)
    (here/'quartic_M1_psi1.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
    if only_even:return
    # Build B action in independent chunks. Each chunk has compact output orbit keys.
    dst=here/'M1_Bpsi';dst.mkdir(exist_ok=True)
    for s in range(0,len(ks),256):
       path=dst/f'b{s:06d}.npz'
       if path.exists():continue
       D=defaultdict(float)
       for j,key in enumerate(ks[s:s+256]):
          w=decode(key);a=BC(w,len(w)+1);cc=codes_for([u for u,v in a])
          for z,(u,v)in zip(cc,a):D[z,j]+=v
       rows=np.array(sorted(set(k for k,j in D)),dtype=np.int64);r={k:i for i,k in enumerate(rows)}
       V=csr_matrix(([v for v in D.values()],([r[k]for k,j in D],[j for k,j in D])),shape=(len(rows),min(256,len(ks)-s)))
       Q=V@P[s:s+256];Q.eliminate_zeros();np.savez_compressed(path,keys=rows,data=Q.data,indices=Q.indices,indptr=Q.indptr,shape=Q.shape)
       if s%2560==0:print('Bpsi',s,len(ks),'rows',len(rows),'elapsed',time.time()-t,flush=True);BC.cache_clear()
if __name__=='__main__':run18(os.environ.get('TIRG_EVEN_ONLY','1')=='1')
