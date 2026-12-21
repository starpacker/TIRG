"""No-unread slice of the physical propagator. Equal signed lag endpoints merged first."""
from lag_cost import *
from record import load as compress
import lag as times
def terminal(p,e,j,mask,rates):
    N=f.Nodes(10)
    lag=(np.arange(4)[:,None]+N.u).reshape(-1)
    assert e[j][1]==0
    a=f.h*f.q(e[j][0])
    out=np.zeros((len(rates),40,N.n))
    if len(e)==1:
        x=p+N.u
        out[:,:10*p]=f.h*N.w*np.exp(-a*(x[None,:]-lag[:10*p,None]))
        for s,u in enumerate(N.u):
            y=u+(1-u)*N.u
            L=legendre.legvander(2*y-1,N.n-1)@N.inv
            out[:,10*p+s]=f.h*(1-u)*(N.w*np.exp(-a*(y-u)))@L
    else:
        V=e[:j]+e[j+1:]
        b=min(t for i,t in V)
        assert 1<=b<=p and all(t==b for i,t in V)
        phi=sum(f.q(i)*(1-2*((mask>>l)&1))for l,(i,t)in enumerate(V))
        x=p+N.u
        target=f.h*N.w*np.exp(-f.h*(rates[:,None]+phi)*(x[None,:]-b))
        out[:,:10*b]=target[:,None,:]*np.exp(-a*(b-lag[:10*b]))[None,:,None]
    return out
def build(dst,rank):
    times.moments=terminal
    with binary()as api:
        for E,i,V,g in branches():
            name=dst/(code(E)+'.npz')
            if name.exists():continue
            tags,L,S,K0,G=compress(E,i,V,g,api,rank)
            with name.open('xb')as out:np.savez(out,tags=tags,L=L,S=S,K=K0,G=G,V=[idx[x]for x in V],i=idx[i])
if __name__=='__main__':
    d=Path(sys.argv[1])if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='tirg-sh-'))
    print(d,flush=True)
    build(d,int(sys.argv[2])if len(sys.argv)>2 else 10)
