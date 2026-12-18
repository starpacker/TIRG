"""Deterministic cross-checks. No random sampling or dynamical proposals."""
from retention import verify,np
from current import data,direct,fourier,st,K,ether,prepare
from scipy.special import roots_hermitenorm,expit,rel_entr

def binary():
    # Closed binary posteriors evaluated by deterministic Gaussian quadrature.
    z,W=roots_hermitenorm(96)
    W=W/np.sqrt(2*np.pi)
    def D(p,q):return rel_entr(p,q)+rel_entr(1-p,1-q)
    def post(p,m,x):
        return expit(np.log(p/(1-p))+(m[1]-m[0])*(x-(m[1]+m[0])/2))
    alpha=np.exp(-.0075)
    gaps=[]
    for p in (.02,.25,.5,.71,.93):
        for q in (.03,.43,.95):
            for a in (.0001,.00299,.003,.01):
                for c in ([-.0005,.003],[0,0],[.0004,.0004],[.0008,-.0008]):
                    c=np.asarray(c)
                    n=np.sqrt(2*a)*np.array([-1,1])
                    m=n+c/np.sqrt(2*a)
                    x=m[:,None]+z
                    r,t=post(p,m,x),post(q,n,x)
                    w=np.array([1-p,p])
                    v=w@(4*r*(1-r))@W
                    penalty=4*max(0,a-.003)+w@np.minimum(c*c/.003,2*abs(c))
                    par=(c[1]-c[0])**2/(8*a)
                    g=w@D(r,t)@W-alpha*(D(p,q)+.5*par*v)+penalty
                    gaps.append(g)
    print('binary posterior slack min, max',min(gaps),max(gaps))
    assert min(gaps)>-2e-12

def field():
    a=np.arange(123*40,dtype=float).reshape(-1,123)
    x=fourier(np.sin(.001713*a*a))*np.array([0,.3,1,2,3]).repeat(8)[:,None]/np.sqrt(K+1.6)
    close,fn,_=prepare()
    try:
        raw=fn(x)
        ref=direct(x)
        delta=np.max(abs(raw-ref))
        W,w,parts=data(x,raw)
        unclip=1+ether.weak.density(x).sum(1)[:,:16][:,::-1]
        defect=np.max(abs(unclip-w))
        print('max FFT and chronological trial discrepancies',delta,defect)
        assert delta<1e-10 and defect<1e-11
        err=[]
        for j,(r,d,t) in enumerate(ref):
            proj=np.outer(r,r)/(r@r) if r@r>0 else np.zeros((123,123))
            op=(np.eye(123)-proj)
            o=(d-t)/2
            k1=.0005*np.linalg.norm(proj@o)**2
            k2=.0005*np.linalg.norm(op@o)**2
            a=.00025*(r@r)
            c=.0005*(r@d)
            p=4*max(0,a-.003)+min(c*c/.003,2*abs(c))
            sym=.00025*np.linalg.norm(d+r)**2
            private=.00025*np.linalg.norm(op@(d+r))**2
            # Be careful to keep each earlier discarded prefix, not the suffix count.
            for i in range(16):
                decay=np.exp(-.0075)**(15-i)
                inj=min(.000446,decay*(.49975*min(.001,k2)+.5*np.exp(-.0075)*k1))
                v=inj-.446*min(.001,k2)+(1-decay)*p
                v+=.000892*(sum(sym for h in range(i))+private)
                err.append(abs(v-parts[j,i].sum()))
        print('max orthogonal projection and prefix discrepancy',max(err))
        assert max(err)<1e-10
    finally:close()
if __name__=='__main__':
    verify()
    binary()
    field()
