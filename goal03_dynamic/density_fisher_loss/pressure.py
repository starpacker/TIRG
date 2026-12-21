"""Two-sided path score on the zero-mode projection, floating-point scale screen."""
from baseline import *
from scipy.optimize import minimize
from offset import herm,zprec
def gram(R):
    T=defaultdict(Counter)
    for (i,j),U in R.items():
        L=defaultdict(Counter)
        for t,v in U.items():L[t.count(61)][tuple(x for x in t if x!=61)]+=v
        for m,V in L.items():
            for n,Q in L.items():
                G=combine(V,{tuple(sorted(122-t for t in h)):v for h,v in Q.items()})
                T[m,n].update({w:x*2 for w,x in G.items()})
    S=[()]+sorted(set.union(*(set(k)for k in T.values()))-{()})
    out=np.zeros((5,5,len(S)))
    for (m,n),w in T.items():
        for i,h in enumerate(S):
            out[m,n,i]=w[h]*sqrt(prod(fac(j)for j in Counter(h).values())/prod(qN[x]for x in h))
    return out
def setup(R):
    G=gram(R)
    x,v=np.polynomial.hermite_e.hermegauss(20)
    x=x/sqrt(zprec);v=v/sqrt(2*np.pi)
    u=herm(x,6)
    J=G.reshape(25,-1)
    W=J@J.T
    w=J[:,0]
    def norm(B):
        t=B.reshape(25,20)
        m=w@(t@v);e=((W@t*t)@v).sum()
        return m,sqrt(max(0.,e-m*m))
    def mul(A,B):return np.einsum('ik,jk->ijk',A,B)
    F=mul(u[:5],u[:5]);f=u[:4]
    def obj(z,beta=(17.,19.,.75,2.2),price=True):
        rho=z[0];d=np.array(z[1:])[:,None]
        mu,sd,sa,sz=beta
        a=mul(f*d,f*d)
        p=np.arange(1,5)[:,None]
        w=np.pad(a,((1,0),(1,0),(0,0)))
        q=np.pad(mul(f*p,f*d),((1,0),(1,0),(0,0)))
        g=np.pad(mul(f[:3]*d[1:]*(p[:3]),f[:3]*d[1:]*(p[:3])),((2,0),(2,0),(0,0)))
        c=F-2*q+g+w*(rho+mu/rho)/2
        m,s=norm(c)
        u0,v0=norm(w)
        L=sd/(2*rho)+sa+sz/sqrt(8*rho)
        # Optimistic floor on the multiplier. Uses only the Gaussian proxy
        # std of |W|^2 and cannot certify the physical dual.
        y=m+.425192*s+v0*L
        return y if price else [y,m,s,u0,v0,L]
    vals=[]
    for beta in [(16,0,0,0),(17,10,.6,2.05),(17,19,.75,2.2),(25,25,.8,2.2)]:
        res=minimize(lambda z:obj(z,beta=beta),[4.,.2,.2,.3,.3],bounds=[(.2,25.)]+[(-1,1)]*4)
        vals.append(dict(z=res.x.tolist(),beta=beta,screen=obj(res.x,beta,False)))
    return vals
if __name__=='__main__':
    out={}
    with engine()as dll:
        for s in (1,-1):
            d,R=forward('A',s,dll)
            x=out[str(s)]=setup(R)
            for y in x:print(s,y['beta'],*[round(k,5)for k in y['screen']],flush=True)
    if '--store'in sys.argv:
        with (here/'path.json').open('x')as fp:json.dump(out,fp,indent=1);fp.write('\n')
