"""Choice of a four-orientation Gaussian score potential. Static design only."""
from pilot import *
from itertools import combinations,product
# columns indexed by sign characters (1,T,V,TV)
H=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])*.25
def inputs(x,V):
    T=np.where(K==45,1.,-1.)
    vs=[T*T,T,V,V*T]
    P,Q,D,N=map(np.stack,zip(*(fields(s*x) for s in vs)))
    D=real(D*np.array(vs)[:,None])*np.sqrt(.00025)
    N=real(N*np.array(vs)[:,None])*np.sqrt(.00025)
    return P,Q,D,N
def moments(P,Q,D,N):
    r=P/P.sum(0);q=Q/Q.sum(0)
    dis=lambda r,q:np.sum(r*np.log(r/q),0)
    ans=[P.mean(0),dis(r,q),dis(r,.25),np.sum(r*np.sum(D**2,-1),0)]
    ans.append(np.sum(r*np.sum((D+N-(D+N).mean(0))**2,-1),0))
    C=np.einsum('ij,jkl->kil',H,D)
    N=N.transpose(1,0,2)
    m=np.concatenate([C,N],axis=1)
    return np.stack(ans,1),m@m.transpose(0,2,1)
def bound(G,k1,k2,method='interval'):
    # k1 multiplies the relative orientation entropy, k2 multiplies the absolute
    # entropy. TV = delta <= sqrt(C/2), so charge 2*k1*delta^2.
    def excess(b,s,lim):
        # max b*x^2+2*s*x - penalty on a centered interval
        s=np.abs(s)
        x=np.minimum(s/np.maximum(-b,1e-20),lim)
        return x*(2*s+x*b)
    out=np.zeros(len(G))
    for i,j in combinations(range(4,8),2):
        # Covariances of d0, d1, d2, d3, n_i - n_j.
        q=G[:,:4,:4]
        m=G[:,:4,i]-G[:,:4,j]
        n=G[:,i,i]+G[:,j,j]-2*G[:,i,j]
        row=q[:,0,0].copy()
        if method=='interval':
            B=q[:,1:,1:]
            # Gershgorin release for cross-terms, with fixed weights.
            edge=np.abs(m[:,1:])
            b=np.abs(B).sum(2)
            rows=[]
            for ratio in (.25,.5,1.,2.):
                d=(b+ratio*edge)-k2/3
                e=n+edge.sum(1)/ratio-2*k1
                rows.append(row+np.sum(excess(d,q[:,0,1:],1),1)+excess(e,m[:,0],1))
            row=np.minimum.reduce(rows)
        elif method=='sub':
            B=np.zeros((len(G),4,4))
            B[:,:3,:3]=q[:,1:,1:]
            B[:,:3,-1]=B[:,-1,:3]=m[:,1:]
            B[:,3,3]=n
            B-=np.diag([k2/3]*3+[2*k1])
            t=np.stack([q[:,0,1],q[:,0,2],q[:,0,3],m[:,0]],1)
            e,U=np.linalg.eigh(B)
            v=np.einsum('nij,ni->nj',U,t)
            row+=np.sum(excess(e,v,2),1)
        else:raise ValueError
        out=np.maximum(out,row)
    # also use the fact that sum of r-weighted individual shift costs is
    # always an upper bound on the *expected* derivative via contraction.
    return out
def build(V,n=512):
    x=fourier(np.random.default_rng(257076813).normal(size=(n,123)))/np.sqrt(K+1.6)
    return tuple(map(np.concatenate,zip(*(moments(*inputs(x[i:i+128],V)) for i in range(0,n,128)))))
def design(shells,n=512):
    for s in shells:
        V=np.where(np.isin(K,s),-1.,1.)
        u,G=build(V,n)
        _,c,j,d,m=np.average(u,weights=u[:,0],axis=0)
        print('hidden shells',s,'C,J,16D,16M',c,j,16*d,16*m,flush=True)
        costs=[]
        for a in [.004,.005,.006,.0075,.01,.012,.015,.02]:
            for b in [.00125,.0015,.002,.0025,.003,.004,.005]:
                g=bound(G,a,b)
                # Use the derivative inequality and integrate. C_theta<=C0+theta D;
                # prior J_theta <= J0+theta M. End potential coefficient at step i
                # equals 1-(1-a)^(15-i) on C, b/a*(1-(1-a)^(15-i)) on J.
                D=np.average(g,weights=u[:,0])
                U=1-(1-a)**16
                V=U*b/a
                init=U*c+V*j
                # conservative b/a at maxima, factor actual prior after each step
                s1=U/a
                dyn=s1*(D+a*d/2+b*m/2)+(16-s1)*(d+b/a*m)
                costs.append((init+dyn,a,b,D*16,init,dyn))
        print('remaining price (C0 included, no gate)',[(round(r*1e3,4),a,b,*np.round(np.array(x)*1e3,4)) for r,a,b,*x in sorted(costs)[:4]],flush=True)
if __name__=='__main__':design([[81],[27,81],[27,36,54,72,81]],1024)
