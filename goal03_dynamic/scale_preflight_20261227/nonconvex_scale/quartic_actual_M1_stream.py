"""Stream first passive-active conditional response in invariant Wick orbit basis.
Auxiliary first insertion only, not physical M or remainder bound."""
from quartic_actual_M1_preflight import *
from scipy.sparse import csr_matrix,save_npz
from multiprocessing import Pool
from itertools import permutations,product
import os,gc
root=here/'M1_groups';root.mkdir(exist_ok=True)
keys=np.asarray(M.keys)
rots=np.array([[M.idx[tuple(k)]for k in keys[:,p]*s]for p in permutations(range(3))for s in product([-1,1],repeat=3)])
def canonical(W):
    rank=W.shape[1]
    if rank==0:return np.zeros(len(W),dtype=np.int64)
    Z=np.sort(rots[:,W],axis=-1)
    return np.min(Z@(np.int64(N)**np.arange(rank-1,-1,-1,dtype=np.int64)),axis=0)
def cgroups():
    D0=tasks();D=defaultdict(lambda:defaultdict(lambda:defaultdict(float)))
    for seq,pat in D0.items():
      for gap,coord in pat.items():
        ts=np.cumsum(np.array(gap)[::-1])[::-1]
        s0=min(tuple(k for t,k in sorted(zip(ts,R[list(seq)]),reverse=True))for R in rots)
        for j,c in coord.items():D[s0][gap][j]+=c
    # avoid empty cancelling patterns; stable numbering/hashes
    return [(seq,[(g,dict(p))for g,p in v.items()if any(abs(c)>1e-25 for c in p.values())])for seq,v in sorted(D.items())]
def compress(P,weights):
    ranks=[];codes=[];out=[]
    for r in sorted(set(map(len,P))):
       ws=[w for w in P if len(w)==r];W=np.array(ws,dtype=int).reshape(len(ws),r)
       invs=np.concatenate([canonical(W[j:j+512])for j in range(0,len(W),512)]) if len(W) else np.array([],int)
       u,idx=np.unique(invs,return_inverse=True);F=np.zeros((len(u),weights.shape[0]))
       # aggregate all inspected monomials before multiply by time weights
       for j in range(0,len(ws),2048):
          v=np.stack([P[w]for w in ws[j:j+2048]])
          np.add.at(F,idx[j:j+len(v)],v)
       out.append(csr_matrix(F@weights));codes.extend(u);ranks.extend([r]*len(u))
    from scipy.sparse import vstack
    return np.array(ranks,dtype=np.int8),np.array(codes,dtype=np.int64),vstack(out,format='csr')
def worker(arg):
    j,seq,items=arg;t=time.time();dst=root/f'g{j:03d}.npz'
    if dst.exists():return j,'existing',0.
    gaps=[g for g,p in items];cols=sorted(set(k for g,p in items for k,c in p.items()if c));ci={k:i for i,k in enumerate(cols)}
    weights=np.zeros((len(gaps),len(cols)))
    for i,(g,p) in enumerate(items):
       for k,c in p.items():
          if k in ci:weights[i,ci[k]]=c
    O=MixedCB();P=O.all(seq,gaps);out={'cols':cols,'seq':seq,'gaps':gaps}
    for label,l in [('C',1),('CB',3)]:
        rank,code,Z=compress(P[l],weights);out[label+'_rank']=rank;out[label+'_code']=code;out[label+'_data']=Z.data;out[label+'_indices']=Z.indices;out[label+'_indptr']=Z.indptr;out[label+'_shape']=Z.shape
    tmp=root/f'g{j:03d}.temp.npz';np.savez_compressed(tmp,**out);tmp.replace(dst)
    return j,dict(Cwords=len(P[1]),CBwords=len(P[3]),C_orbits=len(out['C_rank']),CB_orbits=len(out['CB_rank']),size=dst.stat().st_size),time.time()-t
def run16():
    D=cgroups();n=len(D);t=time.time();print('groups',n,'patterns',sum(len(v)for _,v in D),flush=True)
    todo=[(j,s,p)for j,(s,p)in enumerate(D)if p and not (root/f'g{j:03d}.npz').exists()]
    # Process the cheaper pair-only groups first; memory stays bounded per worker.
    todo.sort(key=lambda z:len(z[1]))
    with Pool(int(os.environ.get('TIRG_PROCS',2)),maxtasksperchild=1)as pool:
       for row in pool.imap_unordered(worker,todo,chunksize=1):
          print(row,'elapsed',time.time()-t,flush=True)
    print('done',n,time.time()-t,flush=True)
if __name__=='__main__':run16()
