"""Joint second stationary dual correction using a generic invariant Wick basis.
Projection only in auxiliary Gaussian metric; physical dynamics and bounds unchanged."""
from quartic_joint_dual_gaussian_norm import *
from scipy.sparse import load_npz,save_npz
from scipy.linalg import eigh
import quartic_mixed_physical_response as MP
from passive_mehler_hodge import Mehler
mass=1.75;qq=K+mass;MP.v=1/qq;MP.cL=mass-1-MP.v.sum()/2
def decode(z):
    rank,code=z;w=[]
    for _ in range(int(rank)):code,k=divmod(int(code),N);w.append(k)
    return tuple(w[::-1])
def run5(limit=100):
    t=time.time();T=load_npz(here/'quartic_joint_dual_orbit_sparse.npz');ks=np.load(here/'quartic_joint_dual_orbit_index.npz')['codes'];Z=np.load(here/'quartic_joint_dual_covariance.npz');A=Z['A'];L=Z['whitening'];W=A@L
    keys=np.asarray(M.keys);rot=np.array([[M.idx[tuple(k)]for k in keys[:,p]*s]for p,s in [(p,s)for p in permutations(range(3))for s in product([-1,1],repeat=3)]])
    index={tuple(z):i for i,z in enumerate(ks)};nold=len(index);rank=ks[:,0];low=list(np.flatnonzero(rank<=3));select=low.copy()
    # Remaining high degree orbits ordered by squared contribution in fixed metric.
    # No physical samples or target fit. Select exactly limit extra words by Gaussian leverage.
    hi=np.flatnonzero(rank>3);score=np.zeros(len(hi))
    for j in range(0,len(hi),4096):
        s=T[hi[j:j+4096]]@W;score[j:j+4096]=np.sum(s*s,axis=1)
    select+=list(hi[np.argsort(score)[-limit:][::-1]])
    def canon(W):
        rank=len(W[0]);W=np.asarray(W,int);Z=np.sort(rot[:,W],axis=-1)
        e=Z@(np.int64(N)**np.arange(rank-1,-1,-1,dtype=np.int64));e.sort(axis=0)
        return e[0],1+np.sum(e[1:]!=e[:-1],axis=0)
    def wt(w,m):return prod(1/qq[k]for k in w)*prod(factorial(n)for n in Counter(w).values())/m
    I=[];J=[];V=[];pwords=[];scales=[]
    for j,i in enumerate(select):
        w=decode(ks[i]);pwords.append(w);_,m=canon([w]);scale=np.sqrt(wt(w,int(m[0])));scales.append(scale)
        p=defaultdict(float)
        p[w]+=sum(qq[k]for k in w)
        for u,v in MP.Cpass(w,9):p[u]-=v
        col=defaultdict(float)
        for r in sorted(set(map(len,p))):
            if r==0:continue # odd polynomial, zero constant exactly
            ww=[a for a in p if len(a)==r and abs(p[a])>1e-24]
            for k in range(0,len(ww),512):
                block=ww[k:k+512];codes,multi=canon(block)
                for u,cd,m in zip(block,codes,multi):
                    k0=(r,int(cd))
                    if k0 not in index:index[k0]=len(index)
                    col[index[k0]]+=p[u]*np.sqrt(wt(u,int(m)))/scale
        for i0_,v in col.items():I.append(i0_);J.append(j);V.append(v)
        if j%10==0:
            print('basis',j+1,len(select),'output',len(index),'elapsed',time.time()-t,flush=True)
            MP.Cpass.cache_clear()
    D=csr_matrix((V,(I,J)),shape=(len(index),len(select)));D0=D[:nold]
    G=(D.T@D).toarray();H=(D0.T@T).toarray();B0=(T.T@T).toarray()
    scale=np.sqrt(np.diag(G));GG=G/scale[:,None]/scale;HH=H/scale[:,None]
    lam,U=eigh(GG);keep=lam>1e-12*lam[-1]
    coef=U[:,keep]@((U[:,keep].T@HH)/lam[keep,None]);coef/=scale[:,None]
    B=B0-H.T@coef-coef.T@H+coef.T@G@coef
    B=(B+B.T)/2;C=W.T@B@W;ev=np.linalg.eigvalsh((C+C.T)/2);op=float(np.sqrt(max(ev[-1],0)));hs=float(np.sqrt(max(np.trace(C),0)))
    src=coef@W
    out=dict(scope='second stationary joint Galerkin dual, Gaussian algebra floating screen only',mass=mass,selected=len(select),selected_rank=dict(Counter(map(len,pwords))),output_orbits=len(index),added_orbits=len(index)-nold,nnz=D.nnz,rank=int(keep.sum()),condition=float(lam[-1]/lam[keep][0]),residual_op=op,residual_HS=hs,conditional_mu_fee=float(.508*np.sqrt(3.116814)*op),min_residual_eigen=float(ev[0]),source_grad_gaussian_HS=float(np.sqrt(np.sum(src*src*np.array([sum(qq[k]for k in w)for w in pwords])[:,None]))),elapsed=time.time()-t)
    (here/'quartic_dual_galerkin_correction.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/'quartic_dual_galerkin_correction.npz',selected=select,words=np.array([list(w)+[-1]*(7-len(w))for w in pwords]),rank=np.array(list(map(len,pwords))),coef=coef,whitened=src,scales=scales,rot=rot,gram=B,fullG=G,fullH=H)
    save_npz(here/'quartic_dual_galerkin_D.npz',D)
    np.savez_compressed(here/'quartic_dual_galerkin_D_index.npz',codes=np.array(list(index),dtype=np.int64))
    print(out,flush=True)
if __name__=='__main__':run5(int(os.environ.get('TIRG_EXTRA',100)))
