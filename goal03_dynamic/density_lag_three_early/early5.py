"""Collapse the OU part before the next insertion crosses the common frame b."""
from tracer import *
from math import factorial
from itertools import product
def packed0(E,J):
    key=np.full(len(J),2**62,np.uint64)
    for r in f.stab(E):
        K=np.sort(np.r_[0,sym[r].astype(np.uint64)+1].astype(np.uint64)[J],axis=1)
        val=np.zeros(len(J),np.uint64)
        for t in K.T:val=128*val+t
        key=np.minimum(key,val)
    return key
def orient(E,A,read,H,mask,s):
    x=np.where(H<0,0,sym[s][H].astype(int)+1)
    q0=np.ones(len(H))
    for k,g in enumerate(read):
        b=idx[g]
        if mask[k]:
            hit=x==123-b
            q0*=iv[b]*hit.sum(axis=1)
            x[np.flatnonzero(hit.any(axis=1)),np.argmax(hit[hit.any(axis=1)],axis=1)]=0
        else:x=np.column_stack([x,np.full(len(H),b+1)])
    active=np.flatnonzero(q0>0)
    return active,packed0(A,x[active]),q0[active]
def frames(E,time,root,A):
    W=np.zeros((len(time.x),3))
    for e,T,b,w in schedules(E):
        if b and tuple(x for x,t in e if not t)==A:W[:,b-1]+=1e6*w*time.interp(np.array([T-b]))[0]
    return W
def measure(A,ids):
    H=digest(ids,7)
    valid=H>=0
    n=valid.sum(axis=1)
    group=sym[list(f.stab(A))]
    gg=np.c_[np.zeros(len(group),np.int32),group+1]
    counts=np.zeros(len(ids),int)
    for g in gg:counts+=np.all(H+1==np.sort(g[H+1],axis=1),axis=1)
    assert np.all(len(group)%counts==0)
    p=np.prod(np.where(valid,iv[H],1.),axis=1)
    for j in range(1,7):p*=1+valid[:,j]*(H[:,:j]==H[:,j,None]).sum(axis=1)
    assert np.all((f.ix[H]*valid[:,:,None]).sum(axis=1)==-np.sum(A,axis=0))
    lam=np.where(valid,q[H],0).sum(axis=1)/1000.
    return H,n,lam,p*counts/len(group)
def post_frame(E,A,H,V,time):
    read=list(E)
    for i in A:read.remove(i)
    reps=shares(E)
    ids=[];data=[]
    W=frames(E,time,None,A)
    M=V@W
    for g in reps:
        for m in product(range(2),repeat=len(read)):
            j,k,wt=orient(E,A,read,H,m,g)
            ids.append(k)
            data.append(M[j]*(wt[:,None]/len(reps)))
    names,inv=np.unique(np.concatenate(ids),return_inverse=True)
    B=np.column_stack([np.bincount(inv,weights=v)for v in np.concatenate(data).T])
    return names,B
def folds():
    # Fock bounds by rank and transferred momentum. Each reaction has a separate
    # map from old normalized order n to new normalized order m.
    val=Counter()
    for (P,Q),v in f.vertices().items():
        p=tuple(f.ix[list(P)].sum(axis=0))
        a,b=len(P),len(Q)
        def pm(H):return factorial(len(H))/prod(factorial(t)for t in Counter(H).values())
        val[a,b,p]+=v**2/(pm(P)*pm(Q))
    bounds=Counter()
    for (a,b,p),s in val.items():bounds[a,b]=max(bounds[a,b],sqrt(s))
    Y=np.zeros((10,8))
    for (a,b),v in bounds.items():
        for n in range(a,8):
            k=n-a+b
            if k:Y[k,n]+=v*sqrt(factorial(n)*factorial(k))/factorial(n-a)
    return Y
def lag(A,rates):
    N=f.Nodes(10)
    Q=sum(f.q(j)for j in A)
    d=np.arange(1,4)[None,None,:]-(np.arange(3)[:,None]+N.u).reshape(1,30,1)
    d=np.maximum(d,0.)
    return np.exp(-f.h*Q*d)*int_exp(f.h*(rates[:,None,None]-Q),d)
def norms5(A,ids,B):
    H,n,lam,p=measure(A,ids)
    levels=np.zeros((8,30))
    for j in range(1,8):
        ok=n==j
        y=B[ok]
        freqs,inv=np.unique(lam[ok],return_inverse=True)
        if not len(freqs):continue
        M=np.stack([np.bincount(inv,weights=w*p[ok])for w in (y[:,:,None]*y[:,None,:]).reshape(len(y),9).T],axis=1).reshape((-1,3,3))
        L=lag(A,freqs)
        levels[j]=np.einsum('nts,nsj,ntj->t',L,M,L)
    return np.maximum(0,levels)
def price(A,E):
    out={}
    for u,i in enumerate(A):
        r=A[:u]+A[u+1:]
        s=tuple((j,0)for j in r)
        for k in range(3):
            key0=f.shape_name(i,s,k)
            if key0 not in out:out[key0]=np.zeros(4)
            y=direct(i,s,k,E[:,10*k:10*k+10])
            out[key0][:3]+=y[:3];out[key0][3]=y[3]
    return {k:v.tolist()for k,v in out.items()}
def run():
    N=Time(18);rate=folds()
    details={};fees={}
    for E in selected():
        src=np.load(tmp/(code(E)+'_D4.npz'))
        H=digest(src['tag'],5)
        V=N.integrate(src['tag'],src['W'])
        for A in sorted(set(tuple(k for k,t in T if t==0)for T,end,b,w in schedules(E)if b)):
            p=tmp/('middle-'+code(E)+'-'+code(A)+'.npz')
            if not p.exists():
                ids,B=post_frame(E,A,H,V,N)
                with p.open('xb')as g:np.savez(g,ids=ids,B=B)
            else:
                info=np.load(p);ids=info['ids'];B=info['B']
            y=norms5(A,ids,B)
            v=(rate@np.sqrt(y))**2
            c=price(A,v)
            fees.update(c)
            details[code(A)]=dict(words=len(ids),norms=y.tolist(),price=c)
            print(code(A),len(ids),np.sqrt(y).sum(axis=1)/10,aggregate(c,lambda _:True)['total'],flush=True)
    a=aggregate(fees,lambda _:True)
    print(a)
    return dict(prices=details,op=rate.tolist(),all=a)
if __name__=='__main__':
    y=run()
    p=local/'middle5.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(y,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        np.testing.assert_allclose(old['all']['matrix'],y['all']['matrix'],rtol=4e-8)
