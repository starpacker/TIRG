"""Independent parity-resolved Fourier contraction, deterministic fields only."""
from entropy import *
from nodes import prepare,trial,basis,fourier,real,K,T,V,ether
import adapt
from itertools import product
waves=np.array([k for k in product(range(-3,4),repeat=3) if sum(z*z for z in k)<=9])
Q=K+1
is45=(K==45)
chi=np.zeros(123,int)
for t,i in enumerate(np.flatnonzero(is45[:61])):chi[i]=chi[122-i]=1<<t
assert (K==9*(waves*waves).sum(1)).all() and np.count_nonzero(chi)==24
def key(y):return (y+6)@np.array([1,13,169])
# All ordered pairs, preserving parity at each output.
pc=chi[:,None]^chi[None,:]
ids=key(waves[:,None]+waves[None,:])
dif=key(waves[:,None]-waves[None,:])
values,tags=np.unique(pc,return_inverse=True)
tags=tags.reshape(pc.shape)
assert np.array_equal(values[tags],pc)
rows=key(waves)
grad=-.18*(waves@waves.T)
def expand(x):
    P=x[:,None]*x[None,:]
    A=np.zeros((len(values),2197),complex)
    B=np.zeros_like(A)
    np.add.at(A,(tags,ids),P)
    np.add.at(B,(tags,ids),grad*P)
    a=A.sum(0)
    U=np.vdot(a,a).real/24
    Ubar=np.vdot(A,A).real/24
    C=a[dif]@x/6
    Cbar=A[tags,dif]@x/6
    F=B.sum(0)[rows]
    Fbar=B[np.searchsorted(values,chi),rows]
    return U,Ubar,C,Cbar,F,Fbar
def clip(f,r=7.5):return f/max(1,np.linalg.norm(f)/r)
def expected(x):
    u,v,c,d,f,g=expand(x)
    w=.3*np.vdot(x,x).real
    return w-u,w-v,clip(f)-c,clip(g)-d
def gate(x,y):
    X=expand(x);Y=expand(y)
    def term(j):
        cx=X[j+2];cy=Y[j+2]
        u=X[j]-Y[j]+.5*np.vdot(y-x,cx+cy).real
        def delta(a,b):return np.vdot(Q*a+b,Q*a+b).real-j*np.vdot(b,b).real
        return u+.00025*(delta(x,cx)-delta(y,cy))
    return term(0),term(1)
def powers(x):
    i,j,k,C,L,z,E,A=ether.tables()
    assert np.array_equal((C[:,16]!=0),(C[:,15]!=0)&((chi[i]^chi[j]^chi[k])==0))
    q=(x[i]*x[j]*x[k]).real@C
    c=L[0]*x[61].real
    val=q[:16]+c
    def h(v,u):return 1+v+(v*v-u)/2+v*(v*v-3*u)/6+(v**4-6*u*v*v+3*u*u)/24
    return h(val,z[0])+(abs(x)**2-1/A)@E,h(q[16]+c[15],z[0,15])
def test(fn):
    Y=np.array([np.cos((np.arange(123)+1)**2/(12+i)) for i in range(9)])
    Y*=np.array([.4,.6,.8,1.,1.1,1.4,2.1,2.7,.95])[:,None]
    X=fourier(Y)/np.sqrt(K+1.6)
    table=fn[1](X[:8])
    M,N=table[:,:,2:125],table[:,:,125:]
    out=np.empty_like(table)
    w,r=trial(X[:8])
    a=np.empty_like(w);b=np.empty_like(r)
    Z=np.empty((8,1,123),complex)
    G=np.empty((8,4))
    for j,x in enumerate(X[:8]):
        y=X[j+1]
        for l,g in enumerate((np.ones_like(T),T,V,T*V)):
            lw,lr,m,n=expected(g*x)
            out[l,j]=np.r_[lw,lr,real(g*m)/np.sqrt(4000),real(g*n)/np.sqrt(4000)]
            a[l,j],b[l,j]=powers(g*x)
        A,B=gate(x,y)
        _,C=gate(V*x,V*y)
        G[j]=[out[0,j,0],A,B,C]
        Z[j,0]=(y-(1-.001*Q)*x-.001*expected(x)[2])/np.sqrt(.002)
    errors=[np.max(abs(table-out)),np.max(abs(w-a)),np.max(abs(r-b)),np.max(abs(fn[2](X[:8],Z)[:,0]-G))]
    assert max(errors)<1e-10
    print('field, weak trial, projected trial, gate errors',errors)
    Nc=N/np.maximum(1,np.linalg.norm(N,axis=2)[:,:,None]/np.sqrt(.025))
    P,_=basis(M-Nc,Nc)
    Pold,_=basis(M-N,N)
    def rem(G,E):
        U=G.transpose(1,0,2)
        return np.max(np.linalg.norm(U-U@E.transpose(0,2,1)@E,axis=2))
    e=max(rem(M-Nc,P),rem(Nc[1:]-Nc[:1],P))
    z=rem(M-Nc,Pold)
    print('new complement residual, old residual, clipped labels',e,z,np.sum(np.linalg.norm(N,axis=2)>np.sqrt(.025)))
    assert e<1.e-12 and z>1.e-8
    adapt.bound=sf.envelope
    def local(table,w,r):return adapt.local(X[:8],table,w,r,.008,.00175,2.2,15.,10.,.4119)
    A=local(table,w,r)
    largest=0.
    for k,g in enumerate((np.ones_like(T),T,V,T*V)):
        perm=np.arange(4)^k
        Z=table[perm].copy()
        # A common orthogonal transformation of both means leaves the support invariant.
        diag=np.r_[g[:62],g[:61]]
        Z[:,:,2:]*=np.tile(diag,2)
        B=local(Z,w[perm],r[perm])
        largest=max(largest,np.max(abs(A-B)))
    assert largest<1e-10
    print('maximum local price change over representative choices',largest)
if __name__=='__main__':
    assert __debug__
    f=prepare()
    try:test(f)
    finally:f[0]()
