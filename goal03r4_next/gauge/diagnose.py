"""Design check. Independent static Gaussian centers, no process realization."""
from quad import *
from scipy.special import rel_entr
from scipy.linalg import hadamard
def gate_test(x,V,data,seed,m=8):
    P,Q,D,N=data
    rng=np.random.default_rng(seed)
    basis=np.concatenate((D,N[1:]-N[0]),0).transpose(1,2,0)
    u,s=np.linalg.qr(basis)
    i=rng.normal(size=(len(x),1,7))
    z=rng.normal(size=(len(x),m,123))
    a=i@u.transpose(0,2,1)
    z-=z@u@u.transpose(0,2,1)
    Z=fourier(a+np.concatenate((z,-z),axis=1))
    nx=len(x)
    q=K+1
    drift=fourier((D+N)[0])/np.sqrt(.00025)-x*q
    X=np.repeat(x,m*2,axis=0)
    Y=((x+.001*drift)[:,None,:]+np.sqrt(.002)*Z).reshape(X.shape)
    def gate(V):
        def step(v):
            _,U,G,W,J=st.action(v)
            return U,G,W,J
        U,G,W,J=step(x*V)
        V1,H,W1,L=step(Y*V)
        def loss(u,g,v,h):
            r,h0=np.repeat(u,m*2,0),np.repeat(g,m*2,0)
            return (r-v+.5*st.dot(V*(Y-X),h0+h-q*(V*(X+Y)))+.00025*(st.norm(h0)-st.norm(h))).reshape(nx,-1)
        return loss(U,G,V1,H),loss(W,J,W1,L)
    A,B=gate(1)
    _,C=gate(V)
    alpha=np.exp(np.minimum(A,0))
    def row(v,w,floor):
        beta=np.clip(np.exp(-w*np.logaddexp(0,-v/w)),.1,1-floor)
        aa=rel_entr(alpha,beta)-alpha+beta
        a,b=1-alpha,1-beta
        val=[aa.mean(1)]
        for l in [1,2,4,8]:
            if l<=m:
                i=a.reshape(nx,2,m//l,l).mean((1,3))
                j=b.reshape(nx,2,m//l,l).mean((1,3))
                val.append((rel_entr(i,j)+j-i).mean(1))
        return np.stack(val,1)*P[0,:,None]
    return np.stack([row(v,w,t) for v in [B,(B+C)/2] for w,t in [(.0025,.000065),(.001,.0005)]],1)
def pilot(s,n):
    V=np.where(np.isin(K,s),-1.,1.)
    rng=np.random.default_rng(189432)
    values=[]
    for i in range(n//24):
        x=fourier(rng.normal(size=(24,123)))/np.sqrt(K+1.6)
        data=inputs(x,V)
        values.append(gate_test(x,V,data,18945+i))
        if (i+1)%4==0:
            w=np.concatenate(values)
            print(len(w),'gate acceptance, antithetic pairs 1,2,4,8',np.round(w.mean(0)*16/.627*1e3,4),flush=True)
    return w
if __name__=='__main__':
    pilot([27,81],384)
