"""Measure the D4 projection residuals using saved temporal factors as exact reals."""
from columns import *
from through import signed as sources
from sixgram2 import array
def smaller(A,work):
    p=code(A)
    Y=np.load(work/('lower5_'+p+'.npz'))['B']
    B=np.load(work/('low6_'+p+'.npz'))['B']
    for h in (Y,B):assert np.linalg.norm(h@h.T-np.eye(len(h)))<1e-12
    ids,X,names,stats=sources(work,A)
    m,_,w=metrics(ids,A[0],A[1:])
    # Numerical multiplication error is added separately using the Frobenius norm.
    norms=np.zeros(7);loss=np.zeros(7)
    for j in range(0,len(m),7000):
        sl=slice(j,j+7000);b=X[sl];d=b-(b@Y.T)@Y
        norms+=np.bincount(m[sl],weights=w[sl]*(b*b).sum(axis=1),minlength=7)
        loss+=np.bincount(m[sl],weights=w[sl]*(d*d).sum(axis=1),minlength=7)
    files=sorted(work.glob('r6_*_'+p+'.npz'))
    assert all(list(np.load(t)['labels'])==[u.replace('-','/')for u in names]for t in files)
    assert max(v[0]for v in stats.values())<45e6 and all(np.load(t)['count']<410e6 for t in files)
    del X
    # Separate parts may interfere. Sum their Hilbert norms.
    acc=err=amp=0.
    for t in files:
        L=np.load(t)['L']
        ids=array(t,'ids')
        table=array(t,'table')
        for a,T in enumerate(L):
            # Time loss on each of the 54 kinetic frequencies.
            G=T.transpose(0,2,1)
            R=G-(G@B.T)@B
            G0=np.zeros((54,G.shape[1],G.shape[1]))
            for j in range(0,len(ids),35000):
                sl=slice(j,j+35000)
                take=ids[sl]%4==a
                if not take.any():continue
                m,rate,w=metrics(ids[sl][take]>>2,A[0],A[1:])
                k=np.rint((rate-2.974*6)/9).astype(int)-1
                assert min(m)==max(m)==6 and min(k)>=0 and max(k)<54
                V=table[sl][take]
                for z in np.unique(k):
                    u=k==z;P=V[u]
                    G0[z]+=P.T@(w[u,None]*P)
            # Cauchy--Schwarz directly on the diagonals, no ill-conditioned trace.
            Z=np.sqrt(np.diagonal(G0,axis1=1,axis2=2))[:,None,:]
            def upper(t):return np.linalg.norm(Z@np.abs(t))
            acc+=upper(G)
            err+=upper(R)
            amp+=upper(abs(G)@abs(B.T)@abs(B))
        del table,ids
    norms[6]=acc**2;loss[6]=err**2
    print(p,acc,err,amp,np.sqrt(loss),flush=True,file=sys.stderr)
    return dict(labels=[n.replace('-','/')for n in names],norms=np.sqrt(norms).tolist(),res=np.sqrt(loss).tolist(),
                major=amp,main=checksum(Y),six=checksum(B))
if __name__=='__main__':print(json.dumps({code(A):smaller(A,Path(sys.argv[1]))for A in groups()if len(A)==2},indent=1))
