"""Signed physical D4 outputs against fixed-momentum Wick tensor powers."""
from theta import *
from ellipse import op_series
from itertools import combinations
@cache
def sets_j(j,r):
    # All unordered Q with required momentum, weighted by number of permutations.
    g=np.full(2*rad+1,-1,int)
    g[rad+mom]=np.arange(123)
    base=np.arange(123)[:,None]if r==2 else np.column_stack(np.triu_indices(123))
    v=g[rad+mom[j]-mom[base].sum(axis=1)]
    keep=v>=base[:,-1]
    Q=np.asarray(np.column_stack([base[keep],v[keep]]),np.int16)
    if r==2:
        coeff=(-.412-.18*np.sum(f.ix[Q[:,0]]*f.ix[Q[:,1]],axis=1))*np.where(Q[:,0]==Q[:,1],1,2)
    else:coeff=-np.where(Q[:,0]==Q[:,2],1/6,np.where((Q[:,0]==Q[:,1])|(Q[:,1]==Q[:,2]),.5,1.))
    return Q,K[Q].sum(axis=1),coeff*iv[Q].prod(axis=1)
def trials(beta):
    h=np.exp(-beta*K)
    return h
def feature(B):
    # Channels h=m-n=-1,0,1,2. Entries include the deconvolution 1/B on the affected old slots.
    x=iv*B
    g=np.full(2*rad+1,-1,int)
    g[rad+mom]=np.arange(123)
    j,k=np.indices((123,123))
    p=mom[j]+mom[k];z0=g[rad+p]
    pair=np.bincount((rad+p).ravel(),(x[j]*x[k]).ravel(),minlength=2*rad+1)
    v=f.ix@f.ix.T
    scale=1/iv
    A=np.zeros((123,4))
    A[:,0]=f.bias*scale*(mom==0)
    A[:,1]=f.lin*B
    agg=np.bincount((rad+p).ravel(),(x[j]*x[k]*(-.412-.18*v)).ravel(),minlength=2*rad+1)
    A[:,2]=scale*agg[rad+mom]
    A[:,3]=-scale*(pair[rad+mom[:,None]-mom[None,:]]@x)/6
    W=np.zeros((123,123,4))
    W[:,:,0]=(z0>=0)*x[z0]*(scale[j]*(-.824+.36*v[k,z0])+scale[k]*(-.824+.36*v[j,z0]))
    W[:,:,1]=-(scale[j]+scale[k])*pair[rad+p]/2.
    return A/B[:,None],W/(B[:,None,None]*B[None,:,None])
def covariance(k,B,C,m):
    H=np.zeros((32,32,32))
    H[tuple(f.ix.T)]=iv*B*C
    # |i| <= 3 and m <= 9. Period 32 therefore suffices at k of length <= sqrt(2).
    return float(np.fft.ifftn(np.fft.fftn(H)**m)[k].real)/factorial(m)
def sumt(I,A,W):
    out=A[I].sum(axis=1)
    for i,j in combinations(range(I.shape[1]),2):out+=W[I[:,i],I[:,j]]
    return out
def folded(beta,r):
    B=trials(beta)
    A,W=feature(B)
    prior=np.zeros((123,28))
    intrinsic=np.zeros((123,4,28))
    one=np.zeros((123,123,28))
    for j in range(123):
        Q,m,c=sets_j(j,r)
        weight=c*B[Q].prod(axis=1)
        intrinsic[j]=np.stack([np.bincount(m,t*weight,minlength=28)for t in sumt(Q,A,W).T])
        for b in Q.T:np.add.at(one[j],(b,m),weight)
        prior[j]=np.bincount(m,weight,minlength=28)
    mixed=np.einsum('jsp,rst->jrtp',one,W,optimize=True)
    return prior,intrinsic,np.ascontiguousarray(mixed)
def high_block(E,N,beta,r,field,arrays0,n):
    B=trials(beta)
    A,W=feature(B)
    prior,intrinsic,mixed=field
    H,d,XX=arrays0
    I=H[d==n,-n:]
    X=XX[d==n]
    nout=n+r-1
    kernels=np.zeros((4,64,len(N.x)))
    for j in range(n):
        V=I[:,j];R=np.delete(I,j,axis=1)
        mass=K[R].sum(axis=1)
        pol=sumt(R,A,W)
        b=mass.argsort();parts=np.bincount(mass)
        off=0
        for a,num in enumerate(parts):
            if num==0:continue
            for pos in range(off,off+num,4000):
                ids=b[pos:min(pos+4000,off+num)]
                P=V[ids];S=R[ids]
                ZX=X[ids]*((iv*B)[S].prod(axis=1)[:,None])
                G=pol[ids,:,None]*prior[P,None,:]+intrinsic[P]
                for x in S.T:G+=mixed[P,x]
                kernels[:,a:a+28]+=(G.reshape(len(P),-1).T@ZX).reshape(4,28,len(N.x))
            off+=num
    time=op_series(N,9000*np.arange(64)+2974*nout)
    return np.einsum('rti,ari->at',time,kernels)
def low_block(beta,arrays0,n):
    H,d,_,V=arrays0
    B=trials(beta)
    A,W=feature(B)
    I=H[d==n,-n:]
    val=sumt(I,A,W)
    return (val*((iv*B)[I].prod(axis=1)[:,None])).T@V[d==n]
def all_fields(N,betas):
    results={code(E):{}for E in selected()}
    for beta in betas:
        for E in selected():
            ids,V2,V3,d=arrays(E,N)
            Z=(digest(ids,5),d,V2,V3)
            data=results[code(E)]
            for n in (4,5):
                data.setdefault(str(n),[]).append(low_block(beta,Z,n).tolist())
            del Z,V2,V3
        for r in (2,3):
            field=folded(beta,r)
            for E in selected():
                inp=np.load(tmp/(code(E)+'18.npz'))
                ids=inp['h2'];Z=(digest(ids,5),metrics(ids,z0(E))[0],inp['v2'])
                data=results[code(E)]
                for n in ([5]if r==2 else [4,5]):
                    key0=f'{n}{r}'
                    data.setdefault(key0,[]).append(high_block(E,N,beta,r,field,Z,n).tolist())
                del Z
            del field
        print(beta,flush=True)
    return results
def projection(E,N,betas,rows):
    weights=N.assignment(E)
    v={};gram={}
    for m in range(6,10):
        A=np.zeros((len(betas),len(N.x)))
        terms={}
        for s,t in rows.items():
            n=int(s)if len(s)==1 else sum(map(int,s))-1
            rot=m-n+1
            if 0<=rot<=3:
                t0=np.array(t)[:,rot,:]
                A+=t0;terms[s]=t0
        C=np.array([[covariance(active(E),trials(x),trials(y),m)for x in betas]for y in betas])
        L=np.linalg.cholesky(C)
        U=np.linalg.solve(L,A)
        gram[m]=U.T@U
        w=f.Nodes(10).w
        scale=lambda U:sum(np.linalg.norm(U@T.T,axis=0)@w for T in weights.values())
        v[m]=dict(whole=scale(U),terms={s:scale(np.linalg.solve(L,a))for s,a in terms.items()},condition=np.linalg.cond(C))
    return dict(norms=v,gram={k:t.tolist()for k,t in gram.items()})
def screen():
    N=Time(18);betas=[0.,.03,.08,.16]
    data=all_fields(N,betas)
    out={}
    for E in selected():
        c=code(E)
        out[c]=projection(E,N,betas,data[c])
        print(c,out[c]['norms'],flush=True)
    return dict(betas=betas,features=data,prices=out)
if __name__=='__main__':
    out=screen()
    p=site0/'dual.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(out,g,separators=(',',':'));g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for k,t in out['prices'].items():
            for m,r in t['gram'].items():np.testing.assert_allclose(r,old['prices'][k]['gram'][str(m)],rtol=3.e-7,atol=1e-25)
