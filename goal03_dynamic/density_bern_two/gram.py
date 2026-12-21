"""Time Gram with post-vertex number operators on all pair shapes."""
import sys
from pathlib import Path
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_lag_two_end'))
from signed import *
home=Path(__file__).resolve().parent
from occ_low import born,project
def low(A,dest,extra):
    s=code(A)
    modes=np.array(sorted(set(idx[x]for x in A)|set(122-idx[x]for x in A)))
    c=len(modes)
    assembly=defaultdict(list)
    def counts(H):return np.array([(H==i).sum(1)for i in modes])
    def append(level,M,B):assembly[level].append(B.T@M@B)
    with np.load(dest/('low6_'+s+'.npz'))as z,np.load(dest/('lower5_'+s+'.npz'))as a:
        x=a['ids'];y=z['ids'];keys=np.union1d(x,y)
        n,_,w=metrics(keys,A[0],A[1:])
        Y=np.zeros((len(keys),z['B'].shape[0]))
        X=np.zeros((len(keys),a['B'].shape[0]))
        Y[np.searchsorted(keys,y)]=z['Y']
        X[np.searchsorted(keys,x)]=a['Y']
        U=np.hstack([X,Y]);B=np.vstack([a['B'],z['B']])
        mult=counts(digest(keys,5))
        for j in range(1,6):
            u=n==j
            D=np.zeros((c,len(B),len(B)))
            project(D,U[u],w[u],mult[:,u])
            append(j,D,B)
        B=z['B']
        del X,Y,U
    raw=np.load(dest/('occ_'+s+'.npz'))
    R=raw['raised']
    lin=1.974-.824**2/2-iv.sum()/2
    append(6,raw['Z'],B)
    append(6,R[0],6*lin*B)
    append(7,R[1],B)
    append(8,R[2],B)
    F=force()
    ids,X,names,_=sources(dest,A)
    H=digest(ids,5)
    n,lam,w=metrics(ids,A[0],A[1:])
    for r,b in [(4,3),(5,2),(5,3)]:
        u=n==r;J=H[u,-r:]
        base=F[b,J]*q[J]/1000.
        W=np.zeros((c,X.shape[1],X.shape[1]))
        for l,i in enumerate(modes):
            s0=base.sum(1)*(J==i).sum(1)-(base*(J==i)).sum(1)
            s1=(extra[b,J,i]*q[J]/1000.).sum(1)
            val=w[u]*(s0+s1)*comb(r+b-1,b)
            W[l]=X[u].T@(val[:,None]*X[u])
        assembly[r+b-1].append(W)
    return modes,assembly
def high(A,dest,mark):
    op=np.array(read('rough')['matrix'])
    ans=defaultdict(list)
    hi=forces().max(axis=0)
    for E in family(A):
        with np.load(dest/('angles_'+paircode(E,A)+'.npz'))as d:
            M=np.load(dest/('mark'+str(mark)+'_'+paircode(E,A)+'.npz'))['M']
            table=bound(A,M,d['L'])
        for u,(m,r)in enumerate(branches):
            left=op[:11,m].copy()
            for j,(a,b)in enumerate(hooks[:-1]):
                n=m-a+b
                scale=factorial(n)*factorial(m)/factorial(m-a)**2
                ans[n].append(table[u,j]*scale)
                left[n]-=np.sqrt(scale*hi[j])
            assert left.min()>-1.e-9
            for n,t in enumerate(left):
                if t>1.e-9:ans[n].append(table[u,-1]*t*t)
    return ans
def matrices(dest):
    extra=born()
    out={}
    def fetch(t):return json.loads((endhome/(t+'.json')).read_bytes())
    check=fetch('occ_low');check2=fetch('tilt')
    for A in groups():
        if len(A)!=2:continue
        s=code(A)
        modes,d=low(A,dest,extra)
        with collect(A,dest)as x:
            labels=list(map(str,x['labels']))
            plain={j:[g for k in ['l','h'] if k+str(j)in x.files for g in x[k+str(j)]]for j in range(1,11)}
        for i,b in enumerate(modes):
            tail=high(A,dest,b)
            for j,name in enumerate(labels):
                m=idx[key(name)[1][0][0]]
                if b not in [m,122-m]:continue
                tag=int(b!=m)+1
                H=slice(10*j,10*j+10)
                for n in range(1,11):
                    pieces=[Y[i,H,H]for Y in d[n]]
                    a=sum(np.sqrt(np.maximum(0.,np.diag(g)))for g in pieces)
                    if n<9:np.testing.assert_allclose(a,check[name][tag-1][n],rtol=1.e-7,atol=1.e-11)
                    more=[g[H,H]for g in tail[n]]
                    y=sum(np.sqrt(np.maximum(0.,np.diag(g)))for g in more)
                    assert np.min(y-np.array(check2[name][tag-1][n]))>-1.e-9
                    out[f'{name}_{tag}_{n}']=np.stack(pieces+more)
                    out[f'{name}_0_{n}']=np.stack([g[H,H]for g in plain[n]])
        print(s,len(out),file=sys.stderr,flush=True)
    assert len(out)==33*30
    return out
if __name__=='__main__':
    data=matrices(Path(sys.argv[1]))
    with Path(sys.argv[2]).open('xb')as fp:np.savez_compressed(fp,**data)
