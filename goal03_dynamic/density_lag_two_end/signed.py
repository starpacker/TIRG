"""Matrix-valued majorants for arbitrary linear combinations of A=2 time nodes."""
import sys
from pathlib import Path
endhome=Path(__file__).resolve().parent
sys.path.insert(0,str(endhome.parent/'density_lag_two'))
from angular2 import *
from through import signed as sources,force
def read(s):return json.loads((pairhome/(s+'.json')).read_bytes())
def term(B,G):return B.T@G@B
def diag(A):return np.maximum(np.diagonal(A,axis1=-2,axis2=-1),0)
def lower(A,work):
    s=code(A)
    z=np.load(work/('low6_'+s+'.npz'))
    a=np.load(work/('lower5_'+s+'.npz'))
    x=a['ids'];y=z['ids']
    keys=np.union1d(x,y)
    n,lam,w=metrics(keys,A[0],A[1:])
    Y=np.zeros((len(keys),z['B'].shape[0]))
    X=np.zeros((len(keys),a['B'].shape[0]))
    Y[np.searchsorted(keys,y)]=z['Y']
    X[np.searchsorted(keys,x)]=a['Y']
    U=np.hstack([X,Y]);B=np.vstack([a['B'],z['B']])
    raw=read('six');D=raw['merged6_'+s]
    T=raw['norm6_'+s]
    out=defaultdict(list)
    for m in range(1,6):
        t=n==m
        G=term(B,U[t].T@(w[t,None]*U[t]))
        np.testing.assert_allclose(diag(G),D['combined'][m],rtol=3e-7,atol=2e-13)
        out[m].append(G)
    out[6].append(term(z['B'],np.array(raw['x6_'+s]['gram'])))
    out[6].append(np.array(T['gram'])*(6*(1.974-.824*.824/2-iv.sum()/2))**2)
    for j in range(2):out[7+j].append(term(z['B'],z['raised'][j]))
    labels=T['labels']
    del X,Y,U
    ids,X,tag,ref=sources(work,A)
    assert labels==[x.replace('-','/') for x in tag]
    H=digest(ids,5)
    n,lam,w=metrics(ids,A[0],A[1:])
    F=force()
    for r,b in [(4,3),(5,2),(5,3)]:
        t=n==r;J=H[t,-r:]
        weight=w[t]*(F[b,J]*q[J]/1000.).sum(axis=1)*comb(r+b-1,b)
        out[r+b-1].append(X[t].T@(weight[:,None]*X[t]))
    return labels,out
def bound(A,G,L):
    # Direction-independent Cauchy majorant of the centered telescoping split.
    m0=L.shape[1]
    out=np.zeros((3,8,m0,m0))
    parity=sum(sum(v)for v in A)%2
    for t,(m,b)in enumerate(branches):
        T=L[54:117]if m==7 else L[117:]
        for k,M in enumerate(G[t]):
            if not M.any():continue
            y=np.arange(max(1,k),min(9*m,k+9*b)+1)
            y=y[y%2==parity]
            U=T[y-1]
            Z=np.concatenate([U[0:1]+U[-1:],np.diff(U,axis=0)],axis=0)/2
            for j,B in enumerate(M.transpose(2,0,1)):
                if not B.any():continue
                d,v=np.linalg.eigh(B)
                S=Z@(v*np.sqrt(np.maximum(d,0.))[None,:])
                c=np.maximum(1e-60,np.linalg.norm(S,axis=(1,2)))
                a=(S*np.sqrt(c.sum()/c)[:,None,None]).transpose(0,2,1).reshape((-1,m0))
                out[t,j]+=a.T@a
    return out
def high(A,work):
    op=np.array(read('rough')['matrix'])
    ans=defaultdict(list)
    hi=forces().max(axis=0)
    for E in family(A):
        with np.load(work/('angles_'+paircode(E,A)+'.npz'))as d:
            table=bound(A,d['G'],d['L'])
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
def collect(A,work):
    s=code(A)
    tag=work/('time_'+s+'.npz')
    if not tag.exists():
        labels,first=lower(A,work)
        tail=high(A,work)
        fields={f'{v}{m}':np.stack(c)for v,t in [('l',first),('h',tail)]for m,c in t.items()}
        with tag.open('xb')as fp:np.savez(fp,labels=labels,**fields)
    return np.load(tag)
def total(X,V,group='lh'):
    S=np.zeros((11,len(V)))
    for name in X.files:
        if name[0]not in group or name=='labels':continue
        j=int(name[1:])
        P=X[name]
        k=np.einsum('ti,gij,tj->gt',V,P,V,optimize=True)
        S[j]+=np.sqrt(np.maximum(0.,k)).sum(axis=0)
    return S
def selectors(X):
    names=list(X['labels'])
    N=f.Nodes(10)
    for tag in sorted(set(s[:2] for s in names)):
        for inner in [False,True]:
            ok=[s for s in names if s.startswith(tag)and bool(int(s[2]))==inner]
            if not ok:continue
            V=np.zeros((len(ok)*10,len(names)*10))
            cells=[]
            for j,t in enumerate(ok):
                k=names.index(t)
                V[10*j:10*j+10,10*k:10*k+10]=np.eye(10)
                cells.append((int(t[2]),int(t[4])))
            yield str(tag),inner,cells,V
def test(X):
    Y={};N=f.Nodes(10)
    for tag,b,cells,U in selectors(X):
        W=np.tile(N.w,len(cells))
        V=W@U
        data={}
        for g in ['l','h','lh']:
            before=total(X,U,g)@W
            after=total(X,V[None,:],g)[:,0]
            assert (after<=before+1.e-9).all()
            data[g]=[float(np.linalg.norm(y))for y in (before,after)]
        Y[tag+str(int(b))]=data
    return Y
def run(work):
    out={}
    for A in groups():
        if len(A)!=2:continue
        with collect(A,work)as z:
            out[code(A)]=test(z)
            print(code(A),out[code(A)],file=sys.stderr,flush=True)
    return out
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
