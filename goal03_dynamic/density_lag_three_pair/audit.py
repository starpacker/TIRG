"""Cross-check ordered drift, two-stage tensor responses and compressed inverses."""
from inverse import *
def all_ordered(j,r):
    if not r:
        if j!=61:return np.empty((0,0),int),np.zeros(0)
        return np.empty((1,0),int),np.array([f.bias])
    if r==1:return np.array([[j]]),np.array([f.lin])
    x=np.indices((123,)*(r-1)).reshape(r-1,-1).T
    grid=np.full(2*rad+1,-1,int)
    grid[rad+mom]=np.arange(123)
    tag=grid[rad+mom[j]-mom[x].sum(axis=1)]
    Y=np.column_stack([x,tag])[tag>=0]
    if r==2:w=-.412-.18*np.sum(f.ix[Y[:,0]]*f.ix[Y[:,1]],axis=1)
    else:w=np.full(len(Y),-1./6)
    return Y,w
def test_slot(B,H):
    V=iv*B
    truth=np.zeros(4)
    for i,j in enumerate(H):
        R=np.delete(H,i)
        for b in range(4):
            Q,U=all_ordered(j,b)
            truth[b]+=V[R].prod()*(U@V[Q].prod(axis=1))
            if b>=2:
                for shift in range(b):
                    old=np.delete(Q,shift,axis=1)
                    for r,k in enumerate(R):
                        hit=(Q[:,shift]+k)==122
                        truth[b-2]+=iv[k]*V[np.delete(R,r)].prod()*(U[hit]@V[old[hit]].prod(axis=1))
    ans=sumt(H[None,:],*feature(B))[0]*V[H].prod()
    return np.max(abs(truth-ans))/abs(truth).max()
def test_cross(beta):
    B=trials(beta);A,W=feature(B)
    mx=0
    for r in [2,3]:
        U,V,J=folded(beta,r)
        for H in [(61,61,61,61,idx[(1,0,0)]),(3,55,111,10,105)]:
            H=np.asarray(H)
            for t,j in enumerate(H):
                R=np.delete(H,t)
                Q,coeff=all_ordered(j,r)
                G=np.column_stack([np.repeat(R[None,:],len(Q),axis=0),Q])
                c=coeff*(iv*B)[Q].prod(axis=1)
                m=K[Q].sum(axis=1)
                y=sumt(G,A,W)*c[:,None]
                truth=np.stack([np.bincount(m,h,minlength=28) for h in y.T])
                got=sumt(R[None,:],A,W)[0,:,None]*U[j,None,:]+V[j]+J[j,R].sum(axis=0)
                mx=max(mx,np.max(abs(got-truth))/np.max(abs(truth)))
        del U,V,J
    return mx
def test_inv():
    # Build cylindrical multiplication using normalized creation and annihilation slots.
    err=0.
    for pairs in [((0,),),((0,0),),((0,1),),((0,),(1,))]:
        for k in [(0,0),(1,1),(2,0),(3,1)]:
            src,cert=blocked(k,pairs,3)
            M=np.zeros_like(cert)
            for read in pairs:
                rows=defaultdict(lambda:np.zeros(len(src)))
                for i,j in enumerate(src):
                    terms={tuple([*k+j,*j]):1.}
                    for r in read:
                        Z=Counter()
                        for m,w in terms.items():
                            h=list(m);h[r]+=1
                            Z[tuple(h)]+=w*sqrt(h[r])
                            if m[r+2]:
                                h=list(m);h[r+2]-=1
                                Z[tuple(h)]+=w*sqrt(m[r+2])
                        terms=Z
                    for t,w in terms.items():rows[t][i]+=w
                a=np.array(list(rows.values()))
                M+=a.T@a/len(pairs)
            err=max(err,np.max(abs(M@cert-np.eye(len(M)))))
    return err
def run():
    a=max(test_slot(trials(.05),np.array(t))for t in [[61]*6+[122],[12,33,61,122,17,0,4],[0,0,122,122,24,13]])
    b=test_cross(.07)
    c=test_inv()
    print(a,b,c)
    assert max(a,b,c)<5e-12
    return dict(ordered=float(a),folded=float(b),inverse=float(c))
if __name__=='__main__':
    data=run()
    p=site0/'audit.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        assert max(old.values())<5.e-12
