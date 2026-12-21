"""Operator pilot by numbers of centred and transverse creation/annihilation operators."""
from forward import *
from math import comb
from itertools import combinations_with_replacement
ms=tuple(sorted(z.modes))
qv=np.asarray(list(map(q,ms)))
ix=np.array(ms)
mc=ms.index(z.zero)
bias=-.824-.824**3/6+sum((.02*(qv-m)-.412)/qv)
lin=m-1-.824**2/2-sum(1/qv)/2
def vertices():
    # Unordered annihilation and creation multisets. Store their accumulated
    # coefficients, restore the ordered Hilbert space metric at the end.
    index={v:i for i,v in enumerate(ms)}
    qo=defaultdict(float)
    total=z.total
    for n in range(4):
        for t in combinations_with_replacement(range(len(ms)),n):
            j=index.get(total(tuple(ms[x]for x in t)) if n else z.zero)
            if j is None:continue
            if n==0:c=bias
            elif n==1:c=lin
            elif n==2:c=-.412-.18*z.dot(ms[t[0]],ms[t[1]])
            else:c=-1/6.
            c*=np.sqrt(qv[j]/prod(qv[x] for x in t))*factorial(n)/prod(factorial(i)for i in Counter(t).values())
            for s in range(1<<n):
                A=tuple(sorted([j]+[122-t[i]for i in range(n)if (s>>i)&1]))
                B=tuple(t[i]for i in range(n)if not (s>>i)&1)
                qo[A,B]+=c
    return qo
def polar(t):
    a=t.count(mc)
    V=tuple(j for j in t if j!=mc)
    b=len(V)
    d=factorial(b)//prod(factorial(i)for i in Counter(V).values())
    return a,b,d
def matrix():
    entries=vertices()
    G=Counter()
    vals=defaultdict(list)
    for (A,B),weight in entries.items():
        a,b,e=polar(A)
        c,d,f=polar(B)
        p=z.total(tuple(ms[x]for x in A))
        if b==d<=1:
            assert A.count(mc)==a and B.count(mc)==c
            vals[a,b,c,d].append(weight)
            continue
        G[(a,b,c,d),p]+=weight**2/(e*f)
    Y=Counter();diag={}
    for (t,p),v in G.items():Y[t]=max(Y[t],v**.5)
    for t,v in vals.items():
        assert len(v)==(1 if t[1]==0 else 122)
        diag[t]=(min(v)+max(v))/2
        Y[t]=(max(v)-min(v))/2
    return diag,Y
def F(n,k):return factorial(n)//factorial(n-k)
def kernel(diag,Y):
    # T on H_{j,n} = j zero Hermite, n nonzero Hermite.
    dg=Counter()
    t=Counter()
    for A,X in [(diag,dg),(Y,t)]:
        for (a,b,c,d),v in A.items():
            for j in js:
                for n in range(6):
                    if a>j or b>n:continue
                    l,r=j-a+c,n-b+d
                    X[l,r,j,n]+=v*(F(j,a)*F(l,c)*F(n,b)*F(r,d))**.5
    M=np.zeros((8,9,3,6))
    L=np.zeros_like(M)
    for (l,r,j,n),v in dg.items():M[l,r,j//2,n]+=v
    for (l,r,j,n),v in t.items():L[l,r,j//2,n]+=v
    return M,L
def price_op(P,M,L):
    out={}
    diag={}
    for key,G in P.G.items():
        S=stabs(*key[:2])
        A=np.zeros((12,P.N.n))
        Ad=np.zeros_like(A)
        T=np.zeros((6,3,3,P.N.n))
        for x,v in G.items():
            a,d=repr0(x,S)
            assert a==x
            weight=np.array([factorial(j)/m**j for j in js])*nu(x)/d
            y=v*weight[:,None]**.5
            T[len(x)]+=y[:,None,:]*y[None,:,:]
        for a in range(M.shape[0]):
            for b in range(M.shape[1]):
                if a+b>11:continue
                U=M[a,b,:,b] if b<6 else np.zeros(3)
                diag2=np.einsum('i,j,ijn->n',U,U,T[b]) if b<6 else 0.
                V=L[a,b]
                high=sum(V[i,n]*np.sqrt(T[n,i,i])for i in range(3)for n in range(6))
                Ad[a+b]+=diag2
                A[a+b]+=(np.sqrt(np.maximum(diag2,0))+high)**2
        name=shape_name(*key)
        out[name]=price(P.N,key,A)
        diag[name]=price(P.N,key,Ad)
    return dict(all=final(out),diagonal=final(diag),fees=out)
if __name__=='__main__':
    d,y=matrix()
    print(d,y,flush=True)
    M,L=kernel(d,y)
    N=Nodes(10)
    P=Propagate(N).all(inputs(N))
    t=price_op(P,M,L)
    print(t['all'],t['diagonal'])
