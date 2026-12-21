"""Static first-OU marked source through four, shell-aware high source norm."""
from scale import *
def source4():
    prev=json.loads((here/'signed3.json').read_bytes())
    ops=raw();out=Counter();details={}
    high=0.;hn=0.
    with native()as api:
        for E,L in consume():
            if len(E)!=1:continue
            i=E[0]
            b=f.abc[i]
            H,U=kernels(E,L)
            vals=U[b][:,0]
            tags=encode(np.array(H,np.uint64))
            _,rate,w=metrics(tags,i)
            # In the fully symmetric output, the l2 norm of a product without
            # symmetrization is larger. Ordered partitions have 7 choose 3 choices.
            n=len(set(int(g[idx[i]])for g in sym))
            assert n==[6,24,12][f.root.index(i)]
            B,A,r,span=ops
            z0=0.;z1=0.
            for t in range(*span[idx[i],]):
                if B[t,0]!=3:continue
                tri=B[t,1:4]
                v=A[t]**2*prod(iv[j]for j in tri)*prod(factorial(c)for c in Counter(tri).values())
                z0+=v;z1+=v*((w*vals**2)@(1/(rate+sum(q[j]for j in tri)/1000.)))
            row=35*z0*(w@vals**2)/n
            hneg=35*z1/n
            high+=row;hn+=hneg
            # Different input degrees share these low output words.
            H=H+[tuple(bytes.fromhex(h))for h in prev[b]]
            vals=np.r_[vals,[v[0]for v in prev[b].values()]]
            ids,M=prop(api,fixed(i,ops),H,i,True)
            for key0,v in zip(ids,M@vals):out[int(key0)]-=v
            for key0,v in zip(closed([t+(idx[i],)for t in H]),vals):out[int(key0)]+=2*f.q(i)*v
            details[b]=[len(H),len(ids),float(row),float(hneg)]
            print(b,details[b],flush=True)
    return out,dict(rank7_symmetric_bound_squared=float(high),negative7_squared=float(hn),counts=details)
def project4(src):
    keys,M=table()
    order=closed(keys)
    mapping={int(k):j for j,k in enumerate(order)}
    low0=np.zeros(len(keys));high0=Counter()
    for k,v in src.items():
        if k in mapping:low0[mapping[k]]+=v
        else:high0[k]+=v
    W=np.array([sqrt(f.nu(tuple(f.ms[j]for j in H))/len({canon(g[list(H)])for g in sym}))for H in keys])
    lam=np.array([sum(f.q(f.ms[j])for j in H)for H in keys])
    from scipy.sparse.linalg import gmres
    B=(-M[1:]).multiply(W[1:,None]).multiply(1/(W[1:]*lam[1:])[None,:]).tocsr()
    y,ok=gmres(B,W[1:]*low0[1:],rtol=2e-13,atol=0.,restart=35,maxiter=12)
    assert ok==0
    psi=y/(W[1:]*lam[1:])
    correction=low0+M@psi
    assert np.linalg.norm(correction[1:]*W[1:])<1e-9
    h=np.asarray(list(high0),np.uint64)
    H=digest(h,6).astype('u1')
    p=base/'marker4.npz'
    if not p.exists():np.savez(p,values=low0,psi=psi,h6=H,f6=np.asarray(list(high0.values())))
    fast=ou_static(src)
    assert abs(fast['shift']-correction[0])<1e-10
    return fast
if __name__=='__main__':
    src,notes=source4()
    answer=project4(src)
    answer.update(notes)
    print(answer)
    dest=top/'static.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(answer,g,indent=1);g.write('\n')
    else:
        saved=json.loads(dest.read_bytes())
        for k,v in answer.items():
            if k!='counts':np.testing.assert_allclose(v,saved[k],rtol=1e-8,atol=2e-10)
