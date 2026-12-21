"""Second transfer in the pilot, finite H, preserving mid-frame Wick contacts."""
from pilot import *
coef=(3/m**2,6/m,1.)
js=np.array([0,2,4])
@cache
def add(H,x):
    a=tuple(sorted(H+(x,)))
    y=[(a,1.)]
    if z.neg(x)in H:
        r=list(H)
        r.remove(z.neg(x))
        y.append((tuple(r),H.count(z.neg(x))/q(x)))
    return y
@cache
def mult(H,V):
    if not V:return [(H,1.)]
    return [(b,c*d)for a,c in add(H,V[0]) for b,d in mult(a,V[1:])]
@cache
def rates(H):
    return (sum(z.q(t)for t in H)+js*z.m)/D
@cache
def stabs(i,s):return stab((i,)+tuple(k for k,r in s))
@cache
def repr0(H,S):return orbit(H,S)
class Propagate:
    def __init__(self,N):
        self.N=N
        self.G=defaultdict(dict)
        self.end=defaultdict(dict)
        self.err=0.
    @cache
    def post(self,diff,k):
        # all three values of j, last row for u=0 boundary.
        rho=(k+js*z.m)/D
        rows=[]
        for t in (*self.N.u,0.):
            if diff:y=self.N.u;b=1.
            else:y=t+(1-t)*self.N.u;b=1-t
            L=legendre.legvander(2*y-1,self.N.n-1)@self.N.inv
            rows.append((np.exp(-np.outer(rho,y-t+diff))*self.N.w[None,:]*b)@L)
        return np.asarray(rows).transpose((1,0,2))
    def direct(self,X,P,k,j):
        # output shape [word, j, t]. j integer cell of new terminal.
        qs=np.asarray([sum(z.q(t)for t in H)for H in X])
        y,idx=np.unique(qs,return_inverse=True)
        M=np.stack([self.post(k-j,v)for v in y])
        return np.einsum('wjtq,qw->wjt',M[idx],P,optimize=False)*np.array(coef)[None,:,None]
    def put(self,X,F,i,rem,j):
        key=(i,rem,j)
        G=self.G[key]
        S=stabs(i,rem)
        for x,v in zip(X,F):
            y,d=repr0(x,S)
            if y in G:G[y]+=v
            else:G[y]=v.copy()
    def endpoint(self,X,F,i,s):
        assert all(r==0 for k,r in s)
        S=stabs(i,())
        b=self.end[i]
        for x,v in zip(X,F):
            for u,w in mult(x,tuple(k for k,r in s)):
                y,d=repr0(u,S)
                if y in b:b[y]+=v*w
                else:b[y]=v*w
    def consume(self,X,key,P):
        i,s,k=key
        N=self.N
        left=sorted({r for b,r in s if r},reverse=True)
        last=left[0]if left else 0
        # On a segment with all the original early labels retained.
        for p in range(k,last-1,-1):
            F=self.direct(X,P,k,p)
            self.put(X,h*F[:,:,:-1],i,s,p)
        F=F[:,:,-1]
        if not left:
            self.endpoint(X,F,i,s)
            return
        for step,ell in enumerate(left):
            V=tuple(v for v,r in s if r==ell)
            s=tuple((v,r) for v,r in s if r<ell)
            S=stabs(i,s)
            A={}
            for x,f in zip(X,F):
                for u,w in mult(x,V):
                    b,_=repr0(u,S)
                    if b in A:A[b]+=f*w
                    else:A[b]=f*w
            X=list(A)
            F=np.stack(list(A.values()))
            d=np.stack([rates(x) for x in X])
            if step<len(left)-1:
                nxt=left[step+1]
                for p in range(nxt,ell):
                    Fp=h*F[:,:,None]*np.exp(-d[:,:,None]*(ell-p-N.u))
                    self.put(X,Fp,i,s,p)
                F*=np.exp(-d*(ell-nxt))
            else:
                R=(z.q(i)+sum(z.q(x)for x,r in s))/D
                # At time p+w relative to y=v, integrate the admissible v.
                def vr(a):
                    T=R-d[:,:,None]
                    b=np.where(T==0.,1.,T)
                    return R/(-np.expm1(-R))*np.where(T==0.,a,-np.expm1(-T*a)/b)
                for p in range(ell):
                    Fp=h*F[:,:,None]*np.exp(-d[:,:,None]*(ell-p-N.u))*vr(np.minimum(1.,ell-p-N.u))
                    self.put(X,Fp,i,s,p)
                self.endpoint(X,F*np.exp(-d*ell)*vr(1.)[:,:,0],i,s)
    def all(self,src):
        for X,d,H in src:
            for key,v in H.items():self.consume(X,key,v)
        for (i,s,p),G in self.G.items():
            assert all(z.total(x+(i,)+tuple(v for v,r in s))==z.zero for x in G)
        for i,G in self.end.items():assert all(z.total(x+(i,))==z.zero for x in G)
        return self
def inputs(N):
    for E,t in groups().items():
        X,d,A,_=N.project(E,t)
        _,H,e=N.reverse(E,X,A,check=False)
        yield X,d,H
def gram(P):
    out={}
    for key,G in P.G.items():
        S=stabs(*key[:2])
        A=np.zeros((10,P.N.n))
        for x,v in G.items():
            a,d=repr0(x,S)
            assert a==x
            for j,y in zip(js,v):A[j+len(x)]+=factorial(j)/m**j*y*y*nu(x)/d
        out[shape_name(*key)]=price(P.N,key,A)
    return out
def report(P):
    t=gram(P)
    return dict(probe_cost=final(t),coefficients=sum(map(len,P.G.values())),
       lag_marks=len(P.G),equal_words={abc[k]:len(v) for k,v in P.end.items()},
       contacts={str(i):sum(len(v) for k,v in P.G.items() if len(k[1])==i) for i in range(3)})
if __name__=='__main__':
    N=Nodes(10)
    print(json.dumps(report(Propagate(N).all(inputs(N))),indent=1))
