"""Degree 1..5 input cost and unexpanded rank-growth contrasts. Temporal float screen."""
from single import *
from tighter import circular
from math import comb
@cache
def force():
    out=np.zeros((4,123))
    for k,t in enumerate(f.ms):
        out[:,k]=upperD(t)
    return out
def volterra(E,d,j):
    fname=tmp/(code(E)+str(d)+'.npz')
    z=np.load(fname)
    H=z['h'+str(j)]
    X=z['v'+str(j)]
    n,lam,w=metrics(H,z0(E))
    return digest(H,5),n,w,X
def z0(E):return z.neg(active(E))
def gram(X,w):return X.T@(w[:,None]*X)
def high(E,d,j):
    H,n,w,X=volterra(E,d,j)
    F=force()
    blocks={}
    for b,y in [(4,3),(5,2),(5,3)]:
        m=n==b;J=H[m,-b:]
        p=w[m]*(F[y,J]*q[J]/1000.).sum(axis=1)
        blocks[b,y]=gram(X[m],p)
    return blocks
def moments(X,items,amp):
    num=0.
    for a,w in amp.items():
        factor=comb(sum(a)-1,a[1])**.5
        num+=factor*np.sqrt(np.maximum(0.,np.einsum('ij,jk,ik->i',X,w,X)))
    return num
def upper(E,d):
    c=high(E,d,2);U=Time(d);N=f.Nodes(10)
    pts=np.linspace(.05,4.,80)
    ranks={}
    T0=U.assignment(E)
    for n in (6,7):
        Q={a:b for a,b in c.items()if sum(a)-1==n}
        # For a late single root all future propagators after D3 have
        # rate >= n*m + |root|_1 * 9. Positivity used only in this scale contrast.
        lam=n*f.m+9*sum(map(abs,active(E)))
        def envelope(x):
            r=x[:,None]*U.quad.u[None,:]
            A=U.interp(r.reshape(-1))
            b=moments(A,None,Q).reshape(r.shape)
            return f.h*x*((np.exp(-lam*f.h*(x[:,None]-r))*b)@U.quad.w)
        y=U.interp(U.x)
        rates=envelope(U.x)
        table={t:np.abs(W)@rates for t,W in T0.items()}
        ranks[n]=dict(pp=pts[::20].tolist(),level=envelope(pts[::20]).tolist(),peak=float(envelope(pts).max()),
                      absolute_grid_sum=float(sum(k@N.w for k in table.values())))
    return ranks
def applied(E,d,api,ops):
    k=z0(E)
    root=tmp/(code(E)+'_D4.npz')
    if not root.exists():
        z=np.load(tmp/(code(E)+str(d)+'.npz'))
        ids,V=z['h3'],z['v3']
        tag,W=shift5(api,ops,(k,),decode(ids),V)
        with root.open('xb')as g:np.savez(g,tag=tag,W=W)
    xx=np.load(root);tag,W=xx['tag'],xx['W']
    n,lam,w=metrics(tag,k)
    return digest(tag,5),n,w,W
def lowergrams(E,H,n,w,X):
    return np.stack([gram(X[n==j],w[n==j])for j in range(6)])
def diagnostic(api,ops,E,d):
    p=Time(d)
    lower=lowergrams(E,*applied(E,d,api,ops))
    c=high(E,d,3)
    out={}
    for k,T in p.assignment(E).items():
        B=np.maximum(0.,np.einsum('ti,nij,tj->nt',T,lower,T))
        boosted={}
        for n in (6,7):
            z={a:v for a,v in c.items()if sum(a)-1==n}
            diag=sum(np.maximum(0.,np.einsum('ti,ij,tj->t',T,v,T))for v in z.values())
            lossy=moments(T,None,z)**2
            boosted[n]=[diag.tolist(),lossy.tolist()]
        out[k]=dict(low=B.tolist(),high=boosted)
    return out
def report(rows):
    A=[defaultdict(dict) for _ in range(3)]
    for k,v in rows.items():
        Q=np.array(v['low'])
        for j in range(3):
            B=Q if j==0 else np.vstack([Q,*[v['high'][r][j-1]for r in [6,7]]])
            tag=k.replace('-','/')
            A[j][tag]=direct(*key(tag),B).tolist()
    return [aggregate(rows,lambda t:True)for rows in A]
def run(d=18):
    ops=spans_array((),raw())
    ans={}
    with native()as api:
        for E in selected():
            R=diagnostic(api,ops,E,d)
            s=report(R)
            h=upper(E,d)
            print(code(E),[v['total']for v in s],h,flush=True)
            ans[code(E)]=dict(prices=s,rows=R,envelope=h)
    allrows={k:v for data in ans.values()for k,v in data['rows'].items()}
    ans['all']=report(allrows)
    print(ans['all'],flush=True)
    return ans
if __name__=='__main__':
    y=run()
    p=local/'probes.json'
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as g:json.dump(y,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for r,b in zip(y['all'],old['all']):np.testing.assert_allclose(r['total'],b['total'],rtol=1e-7)
