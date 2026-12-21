"""Vector Bernstein representations, per-node angular moment bounds and exact contact occupancy."""
from contact import *
def controls(n):
    # Product of nine affine factors, evaluated directly in the Bernstein basis.
    x=(lag.f.Nodes(10).u).astype('f8')
    t=np.arange(n)[:,None]/n
    B=np.empty((n,10,10))
    for k in range(10):
        Y=np.ones((n,1))
        for j in range(10):
            if j==k:continue
            a=(t-x[j])/(x[k]-x[j]);b=(t+1/n-x[j])/(x[k]-x[j])
            m=Y.shape[1]
            Z=np.zeros((n,m+1))
            Z[:,:m]+=Y*(m-np.arange(m))[None,:]/m*a
            Z[:,1:]+=Y*(1+np.arange(m))[None,:]/m*b
            Y=Z
        B[:,:,k]=Y
    for degree in range(10):
        for y in np.arange(10)/9:
            coeff=np.array([lag.comb(9,j)*y**j*(1.-y)**(9-j)for j in range(10)])
            out=coeff@(B@(x**degree)).T
            np.testing.assert_allclose(out,((np.arange(n)+y)/n)**degree,atol=2e-14,rtol=1e-12)
    return B.reshape(n*10,10)
def grams(G,B):
    U=B@G
    return np.maximum(0.,np.sum(U*B,axis=-1))
def high(ang,rh,s,B):
    ref=json.loads((hereb/'contacts.json').read_bytes())
    op0=np.array(json.loads((adj/'scale.json').read_bytes())['op'])
    _,op=main_terms(ang,s)
    out=np.zeros((12,3*len(B)))
    for tag in lag.parts(s):
        F=grams(np.asarray(ref[tag]),B)
        out+=op0[:,7,None]*np.sqrt(F).sum(axis=0).reshape(1,-1)
        P,cmp=pieces(ang,rh,s,tag)
        M=np.zeros((len(branch),8,3*len(B)))
        for j,k,T,U,G,hi,r,f0 in P:
            X=(B@T.reshape(len(T),3,10,-1)).reshape(len(T),3*len(B),-1)
            M[j]+=point(X,U,G,hi)*scale(branch[j][0])[:,None]**2
        for t in range(M.shape[-1]):
            out[:,t]+=bill(np.sqrt(M[:,:,t]),op).sum(axis=1)
        print(s,tag,np.max(out),flush=True)
    return out.reshape(12,3,len(B))
def stage(ang,rh,sub):
    B=controls(sub)
    return {s:high(ang,rh,s,B)for s in 'ad'}
if __name__=='__main__':
    sub=int(sys.argv[3])
    vals=stage(Path(sys.argv[1]),Path(sys.argv[2]),sub)
    p=hereb/('angles'+str(sub)+'.npz')
    if '--store' in sys.argv:
        with p.open('xb')as g:np.savez_compressed(g,**vals)
    if p.exists():
        h=np.load(p)
        for s in vals:np.testing.assert_allclose(vals[s],h[s],rtol=1e-6,atol=1e-12)
