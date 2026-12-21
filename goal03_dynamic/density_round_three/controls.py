"""A3 degree-36 coefficient perturbations from node, arithmetic and quadrature-weight errors."""
from norms3 import *
def bound_ap(E):
    N=Time(18)
    beta=f.h*sum(f.q(i)for i in E)
    table=defaultdict(lambda:np.zeros(18))
    @cache
    def estimate(n,integrate):
        u=N.N.u if integrate else np.array([1.])
        y=u[:,None]
        xx=N.x[None,:]
        vals=[]
        for c in range(4):
            a=(n-c/4)*y
            b=a-y/4
            d=np.maximum(abs(a-xx),abs(b-xx))
            assert d.min()>4.e-4
            C=[]
            for j in range(18):
                l=np.arange(18)!=j
                r=np.abs(xx[:,l]-xx[:,j:j+1])
                assert r.min()>.06
                amp=np.prod(d[:,l]/r,axis=1)
                eps=(1.e-12+np.sum(1.5e-14/d[:,l]+1.5e-14/r,axis=1))
                v=amp*eps
                C.append(float(N.N.w@(v*np.exp(beta*n*(1-u))*n))if integrate else float(v[0]))
            vals.append(C)
        return np.amax(vals,axis=0)*1.01
    for early,T,b,w in schedules(E):
        def submit(n,j,ell,k,flag):
            i,t=early[j]
            s=tuple((a,max(0,r-ell))for a,r in early[:j]+early[j+1:])
            label=f.shape_name(i,s,k).replace('/','-')
            table[label]+=abs(w)*1e6*estimate(n,flag)
        for k in range(T-b):
            for j in range(3):submit(T-b-k,j,b,k,True)
        for l in range(b):
            for k in range(b-l,T-l):
                for j,(i,t)in enumerate(early):
                    if t<=l:submit(T-l-k,j,l,k,False)
    return {t:float(max(v)+1.e-8)for t,v in table.items()}
if __name__=='__main__':
    for E in selected():
        d=bound_ap(E)
        print(code(E),max(d.values()),sum(d.values()))
