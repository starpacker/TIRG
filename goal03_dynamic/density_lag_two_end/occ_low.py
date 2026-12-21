"""Post-D4 number operators for all inputs through sixth degree."""
from signed import *
import exchange as ex
def born():
    # Sum of new occurrences times the original pure birth energy.
    coord=np.asarray(f.ix)
    codes=coord@[1,16,256]
    out=np.zeros((4,123,123))
    x=np.arange(123)
    for j,c in enumerate(codes):
        lim=2500
        lut=np.full(2*lim+1,-1)
        lut[lim+codes]=x
        hits=lut[lim+c-codes]
        ok=hits>=0
        p=x[ok];u=hits[ok]
        g=-.412-.18*np.sum(coord[p]*coord[u],axis=1)
        out[2,j,p]=4*g*g*iv[p]*iv[u]
        r=lut[lim+c-codes[:,None]-codes[None,:]]
        i,k=np.nonzero(r>=0)
        out[3,j]=np.bincount(i,weights=.5*iv[i]*iv[k]*iv[r[i,k]],minlength=123)
    for j in [2,3]:np.testing.assert_allclose(out[j].sum(1)/j,force()[j],rtol=2e-13)
    return out
def energy(G,B):return np.sqrt(np.maximum(0.,np.einsum('it,ij,jt->t',B,G,B)))
def project(y,G,w,indices):
    for i,r in enumerate(indices):
        y[i]+=G.T@((w*r)[:,None]*G)
def cover(dest,A,api,extra):
    s=code(A);T=read('six')['norm6_'+s]
    labels=T['labels']
    modes=np.array(sorted(set(idx[x]for x in A)|set(122-idx[x]for x in A)))
    c=len(modes)
    tags=np.zeros((c,9,10*len(labels)))
    def counts(H):return np.array([(H==i).sum(1)for i in modes])
    z=np.load(dest/('low6_'+s+'.npz'))
    a=np.load(dest/('lower5_'+s+'.npz'))
    x=a['ids'];y=z['ids'];keys=np.union1d(x,y)
    n,lam,w=metrics(keys,A[0],A[1:])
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
        for t in range(c):tags[t,j]=energy(D[t],B)
    del X,Y,U
    F=force()
    def upper(H,w,r,b):
        a=F[b,H]*q[H]/1000.
        R=counts(H)
        for l,i in enumerate(modes):
            pre=a.sum(1)*R[l]-(a*(H==i)).sum(1)
            post=(extra[b,H,i]*q[H]/1000.).sum(1)
            yield (pre+post)*comb(r+b-1,b)
    ids,X,names,_=sources(dest,A)
    assert [u.replace('-','/') for u in names]==labels
    H=digest(ids,5)
    n,lam,w=metrics(ids,A[0],A[1:])
    for r,b in [(4,3),(5,2),(5,3)]:
        u=n==r;J=H[u,-r:]
        tags[:,r+b-1]+=np.sqrt(np.maximum(0.,np.array(list(upper(J,w[u],r,b)))@(w[u,None]*X[u]**2)))
    del X
    B=z['B'];d=len(B)
    P=ex.Pairs6(A,dest)
    raised=np.zeros((3,c,d,d))
    def stream():
        for key0,U in ex.blocks(P,B):
            n,rate,w=metrics(key0,A[0],A[1:])
            words=digest(key0,6)
            project(raised[0],U,w,counts(words))
            for b in (2,3):project(raised[b-1],U,w,upper(words,w,6,b))
            yield key0,U
    cap={'dd':1600000,'da':4000000,'ac':3300000,'dc':4000000}[s]
    out=dest/('occ_'+s+'.npz')
    if not out.exists():
        R=ex.erase(api,A,d,stream(),cap)
        del P
        hits,E,G=ex.restore(api,R,d,cap)
        del R
        np.testing.assert_allclose(G,read('six')['x6_'+s]['gram'],atol=1e-9,rtol=1e-7)
        Z=np.zeros((c,d,d))
        for j in range(0,E.used,48000):
            sl=slice(j,min(j+48000,E.used))
            words=digest(E.x[sl],6)
            n,rate,w=metrics(E.x[sl],A[0],A[1:])
            project(Z,E.z[sl],w,counts(words))
        del E
        with out.open('xb')as h:np.savez(h,Z=Z,raised=raised)
    else:
        tmp=np.load(out);Z=tmp['Z'];raised=tmp['raised']
    lin=1.974-.824**2/2-iv.sum()/2
    for t in range(c):
        tags[t,6]+=energy(Z[t],B)+6*abs(lin)*energy(raised[0,t],B)
        tags[t,7]+=energy(raised[1,t],B)
        tags[t,8]+=energy(raised[2,t],B)
    data={}
    for j,name in enumerate(labels):
        i=idx[key(name)[1][0][0]]
        data[name]=tags[np.searchsorted(modes,[i,122-i]),:,10*j:10*j+10].tolist()
    print(s,'done',np.linalg.norm(tags),file=sys.stderr,flush=True)
    return data
def start(dest):
    extra=born()
    data={}
    with ex.lib()as api:
        for A in groups():
            if len(A)==2:data.update(cover(dest,A,api,extra))
    return data
if __name__=='__main__':print(json.dumps(start(Path(sys.argv[1])),separators=(',',':')))
