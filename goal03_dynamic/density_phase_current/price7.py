"""Signed pricing prototype. Keep both signs of D and all 7959 low-frequency tests."""
from pathlib import Path
import sys,json,numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_full_drift'))
import balance as bl
F,s=bl.F,bl.s
names=['a','c','ad','ac','dc','ae']
def partition(space,n):
    assert json.loads((space/'head.json').read_bytes())==s.meta
    tabs=[]
    for j in range(128):
        b=np.fromfile(space/f'p{j}','V16,<i8,<i8')
        a=b['f0'].copy().view('u1').reshape(-1,16)
        sel=((a[:,1:]!=0).sum(1)+a[:,0])==n
        b=b[sel];a=a[sel,:n+1]
        labels=a[:,1:].copy()
        labels[labels==0]=62
        labels.sort(axis=1)
        code=np.ascontiguousarray((labels-1).astype('u1')).view('>u'+str(n)) if n==8 else np.ascontiguousarray(np.c_[labels-1,np.zeros(len(b),dtype='u1')]).view('>u8')
        tab=np.empty(len(b),dtype='u8,i8,i8')
        tab['f0']=code.ravel()
        tab['f1']=b['f1'];tab['f2']=b['f2']
        tabs.append(tab)
    whole=np.concatenate(tabs);del tabs
    idx=np.argsort(whole['f0'])
    return whole[idx]
def stream(dest,n,tab):
    full=np.zeros((7,7));sub=np.zeros((7,7))
    rhs=np.zeros((7959,6));cursor=0
    with (dest/f'rows{n}.bin').open('rb')as f:
        for blob in iter(lambda:f.read(72*65536),b''):
            words=np.frombuffer(blob,'>u8').reshape(-1,9)[:,0].copy()
            if n==7:words-=128
            assert np.all(words[:-1]<words[1:])
            rates=np.frombuffer(blob,'i4').reshape(-1,18)[:,2]/500
            V=np.frombuffer(blob,'d').reshape(-1,9)[:,2:]
            delta=rates-144
            D=delta+float(bl.alpha)*rates*(delta>0)
            full+=V.T@(V*(rates/D)[:,None])
            sub+=V.T@(V*(rates/D*(delta<0))[:,None])
            nxt=int(np.searchsorted(tab['f0'],words[-1],side='right'))
            slab=tab[cursor:nxt]
            k=np.searchsorted(words,slab['f0'])
            assert np.array_equal(words[k],slab['f0'])
            assert np.all((slab['f1']>0)==(delta[k]<0))
            a=(np.sqrt(rates*abs(delta))/D)[k]*slab['f2']/(1<<40)
            col=np.abs(slab['f1'])-1
            for i in range(6):rhs[:,i]+=np.bincount(col,a*V[k,1+i],minlength=7959)
            cursor=nxt
    assert cursor==len(tab)
    return full,sub,rhs
def reduce_matrix(space,d,e,r):
    # Leading five coordinates as in density_extra_freq. Last six current defects.
    V,M,eps,*_=bl.assemble()
    A=np.zeros((11,11))
    A[:5,:5]=np.asarray((V+M)[:5,:5],float)
    A[5:,5:]=d[1:,1:]
    A[0,5:]=A[3,5:]=d[0,1:]
    A[2,5:]=e[0,1:]
    x=np.array(bl.read('density_extra_freq/vectors')['inverse'],float)*1e-18
    A[:5,5:]+=x@r
    A[5:,:5]=A[:5,5:].T
    from scipy.linalg.lapack import dposv
    mat=s.matrix(space)
    l=np.empty(mat.shape,dtype='d',order='F')
    for j in range(0,len(l),256):l[j:j+256]=mat[j:j+256]/(1<<40)
    decomp,y,inf=dposv(l,r.copy(order='F'),lower=1,overwrite_a=1)
    assert not inf
    corr=r.T@y
    np.testing.assert_allclose(corr,corr.T,atol=1e-7)
    A[5:,5:]+=corr
    return A,dict(inverse=corr.tolist(),direct=d.tolist(),low=e.tolist(),matrix=A.tolist())
def screen(A):
    q=A[1:5,1:5]
    ix=[0,*range(5,11)]
    u=A[1:5,ix]
    Z=A[np.ix_(ix,ix)]-u.T@np.linalg.solve(q,u)
    k=float(bl.k)
    b=np.array([x['mean'] for x in json.loads((root/'graph.json').read_bytes())['results'].values()])
    mean=b+Z[0,1:]/(2*k)
    C=Z[0,0]*Z[1:,1:]/(4*k*k)
    assert np.linalg.eigvalsh(C).min()>0
    selection={}
    for subset in ([0,1],[2,3,4],[0,1,2,3,4]):
        v=np.zeros(6)
        v[subset]=np.linalg.solve(C[np.ix_(subset,subset)],mean[subset])
        v/=max(abs(v))
        mu=v@mean
        bound=np.sqrt(v@C@v)
        selection[str(subset)]=dict(v=v.tolist(),center=mu,error=bound,margin=mu-bound)
    return dict(center=mean.tolist(),err=np.sqrt(C.diagonal()).tolist(),cov=C.tolist(),select=selection)
def run(dest,space):
    data=[]
    for j in (7,8):
        tab=partition(space,j)
        print(j,len(tab),flush=True,file=sys.stderr)
        data.append(stream(dest,j,tab))
        del tab
    mat,metadata=reduce_matrix(space,*[sum(items)for items in zip(*data)])
    return dict(names=names,**screen(mat),**metadata)
if __name__=='__main__': print(json.dumps(run(*map(Path,sys.argv[1:3])),indent=1))
