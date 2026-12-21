"""Endpoint interpolation screen, uncompressed camera time kernels, conditional on pre-D3 table."""
from mass import *
from math import factorial as fac,comb
sys.path.insert(0,str(root0.parent/'density_lag_two_end'))
from back import operators
def floor_error(a,d,n):
    return sum(comb(d,j)*a**(n-j)/fac(n-j)for j in range(d+1))
def X(Y,b):
    V=np.zeros_like(Y)
    n=np.arange(1,len(Y))
    V[1:]+=Y[:-1]*np.sqrt(n/f.q(b))
    V[:-1]+=Y[1:]*np.sqrt(n/f.q(b))
    V[0]=0.
    return V
def schedule(T,p,e):
    for j,(b,t)in enumerate(e):
        if sum(r==0 for a,r in e)==1 and t==0:
            V=e[:j]+e[j+1:]
            for k in range(min(r for a,r in V)if V else p+1):yield ((b,t),),V,k,None,0
    for A,V,k,y in each(e,p):
        if len(A)!=2:continue
        for j,(b,t)in enumerate(A):
            if y is None or t<=y:yield A,V,k,y,j
def tag0(A,k,y,j):
    i=A[j][0]
    s=tuple((b,0 if y is None else max(0,r-y))for b,r in A[:j]+A[j+1:])
    return f.shape_name(i,s,k) if s else f.abc[i]+'/'+str(k)
def price(out):
    data={}
    for tag,B in out.items():
        i,s,k=key(tag)
        data[tag]=direct(i,s,k,np.repeat(B[:,None]**2,10,axis=1)).tolist()
    return aggregate(data,lambda _:True)
def times():
    op=operators()
    tab=json.loads((root0/'mass.json').read_bytes())
    vals=defaultdict(lambda:defaultdict(lambda:np.zeros(len(op))))
    source=groups()
    C=comb(20,10)
    for T,w,p,e,E,low,g,G in itineraries():
        M=np.array(tab[code(E)][source[E].index(G)])
        phase=1e6*f.h*abs(w)*(.5 if low[0]==low[1]else 1.)
        M*=phase
        b=low.count(0)
        n0=len(g[0])
        n1=n0+len(g[1])+2
        n2=n1+len(g[2])+2
        alpha=83.974*f.h
        for A,V,k,y,j in schedule(T,p,e):
            tag=tag0(A,k,y,j)
            T0=max(t for _,t in A)
            same=y is None
            last=min(t for _,t in V)if V else p+1
            cut=not V and k+(T0 if same else y)==p
            dt=last-T0-k if same else 1
            assert dt>0
            if cut and same:dt=.5
            qA=sum(f.q(a)for a,t in A)*f.h
            for n,u in enumerate(M):
                if u==0.:continue
                assert n<=n2
                pre=max(n,n1 if b else 0,n0 if b==2 else 0)
                for r,mag in enumerate(op[:,n]):
                    if not mag:continue
                    # gamma rank r after third force. All V readings still to be incorporated.
                    z=max(n,pre,r+len(V))*alpha
                    lag=max(qA,alpha*(r+len(V)),pre*alpha if cut else 0)
                    d=(b+1+int(same))if cut else int(same)
                    v=np.zeros(11)
                    assert r+len(V)<11
                    v[r]=mag*u*dt*f.h**2
                    for x,t in sorted(V,key=lambda t:-t[1]):v=X(v,x)
                    inc=op@v
                    k0=str(len(A))
                    vals[k0+' lag'][tag]+=inc*floor_error(lag,d,10)/(C*np.sqrt(21))
                    if cut:vals[k0+' cut'][tag]+=inc*floor_error(pre*alpha,b,10)/C
                    vals[k0+' Gauss'][tag]+=inc*floor_error(max(z,qA),b+int(same and not V),20)/(21*C*C)
                    vals[k0+' mass'][tag]+=inc
    return {t:price(a)for t,a in vals.items()}
if __name__=='__main__':print(json.dumps(times(),indent=1))
