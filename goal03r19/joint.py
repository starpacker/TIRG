"""Conditional Gaussian integration of the B two-insertion term, no paths."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
import diag as d
import numpy as np
from time import perf_counter

ft=d.ft
h=d.h
w=d.w
i,j,l=d.i,d.j,d.l
ks=d.k[i[:,0]]
qs=ks+2.
# Each orbit tuple is unique and both orientations occur.
orders=[np.argsort(x) for x in i]
counts=[len(np.unique(x)) for x in i]
assert counts==[6,12,24]
assert all(len(set(zip(a,b)))==24 for a,b in zip(j,l))
assert np.all(ks==[9,18,45])
neg=(2,0,1)
pos=(1,2,0)

def nodes(n):
    t,p=np.polynomial.legendre.leggauss(n)
    return (t+1)/2,p/2

def gaussian(rng,n):
    x=rng.normal(size=(n,123))
    lo=x[:,:61]+1j*x[:,62:]
    X=np.column_stack((lo,x[:,61]*np.sqrt(2),lo[:,::-1].conj()))
    return (X/np.sqrt(2*ft.q)).T.copy()

def coeff(g,t,mm):
    """Rows of three coefficients with w included."""
    rates=ks+mm
    prop=np.exp(-qs*t)
    var=-np.expm1(-2*qs*t)/qs
    B=w*np.exp(-rates*g)
    L=-w*np.exp(-(rates.sum()-rates)*g)
    return B,L,prop,var

def moments(Y,parts,s,t,mm):
    """Conditional mean, variances by chaos. Shape (2,batch), odd first."""
    G,H=parts
    B,L,prop,var=coeff(h-s-t,t,mm)
    M=Y[i]*prop[:,None,None]
    C=B[:,None,None,None]*G
    D=L[:,None,None,None]*H
    # Each variable X_i enters linearly via H_i and through two products.
    E=C*M[pos,:,:][:,None,:,:]
    F=C*M[neg,:,:][:,None,:,:]
    lin=D+F[neg,:,:,:]+E[pos,:,:,:]
    const=(D*M[:,None,:,:]+
            C*(M[pos,:,:]*M[neg,:,:])[:,None,:,:]).real.sum((0,2))/24
    first=0.
    for row,(order,num) in enumerate(zip(orders,counts)):
        a=lin[row,:,order,:].reshape(num,24//num,2,-1).sum(1)
        first=first+(var[row]/24**2)*(np.abs(a)**2).sum(0)
    second=np.einsum('i,ipkz->pz',var[list(neg)]*var[list(pos)],np.abs(C)**2)/24**2
    return const,first,second

# Precompute the rows of the quadratic convolution used by the camera.
lab=ft.labels
sub=d.coefs[lab].indices
rs,cs=d.a[sub],d.b[sub]
act=d.f[lab][:,sub]
sym2=d.coefs[lab][:,sub]
ix=np.searchsorted(lab,np.minimum(i,122-i))
def expand(x):
    a=x[ix]
    return np.where(i[:,:,None]>61,a.conj(),a)

def prepare(Y,mm,first=None):
    xy=Y[d.a]*Y[d.b]
    Y2=d.full(d.mat@xy)
    if first is not None:
        S=Y2[len(Y2)//2].real
        U=np.einsum('ij,ij->j',Y2,Y2.conj()).real
        first.append(np.exp(.5*(ft.mass-1)*S-U/24))
    O=(mm-1)*Y-d.full(d.cubic(Y2,Y,d.diff62))/6
    E=d.full(d.f@xy)
    q=d.k+mm
    def evaluator(s):
        L=np.exp(-s*q)
        C=-np.expm1(-2*s*q)/q
        r=mm-1-C.sum()/2
        v=L[:,None]*Y
        P=L[:,None]*O
        Q=L[:,None]*E
        uv=xy*(L[d.a]*L[d.b])[:,None]
        vv=d.full(d.mat@uv)[d.diff21]
        def jac(x):
            return r*x[lab]-.5*np.einsum('ij,kij->kj',x,vv)
        J1=expand((2*r*v[lab]+jac(v))/3)
        J2=expand(act@uv[sub])
        # The two derivatives need only contact rows; use the 741 retained pairs.
        vr,vc=v[rs],v[cs]
        p=vr*P[cs]+vc*P[rs]
        z=vr*Q[cs]+vc*Q[rs]
        G1=expand(jac(P)+act@z)
        G2=expand(jac(Q)+act@p)
        B1=(d.pair0*C[l]+d.pair1*C[j])[:,:,None]
        B2=-(C[l]+C[j])[:,:,None]/2
        def pair(x,y):
            return x[neg,:,:]*y[pos,:,:]+x[pos,:,:]*y[neg,:,:]
        X=v[i]
        T=P[i]
        U=Q[i]
        if first is not None:
            K1=pair(J2,X)+B1*X.conj()
            K2=pair(J1,X)+B2*expand(vv[:,61]).conj()
            first.append((J1,J2,K1,K2))
        H1=pair(G2,X)+pair(J2,T)+pair(J1,U)+B1*T.conj()+B2*expand(sym2@z).conj()
        H2=pair(G1,X)+pair(J1,T)+pair(J2,U)+B1*U.conj()+B2*expand(sym2@p).conj()
        return np.stack([G1,G2],axis=1),np.stack([H2,H1],axis=1)
    return evaluator

def data(Y,ns=3,nt=4,mm=4.5):
    evaluator=prepare(Y,mm)
    out=np.zeros((2,Y.shape[1]))
    for z,p in zip(*nodes(ns)):
        s=h*z
        parts=evaluator(s)
        for v,u in zip(*nodes(nt)):
            mu,v1,v2=moments(Y,parts,s,v*(h-s),mm)
            out+=2*p*(1-z)*u*(mu*mu+v1+v2)
    return out.T

def all_data(Y,ns=5,nt=4,mm=4.5):
    """Columns wt,b,f,p2odd,p2even, with first charges per unit h."""
    first=[]
    evaluator=prepare(Y,mm,first)
    n=Y.shape[1]
    out=np.zeros((5,n))
    out[0]=first.pop()
    leg=Y[i]
    prod=Y[j]*Y[l]
    q=ks+mm
    rates=np.stack((q,q.sum()-q))[:,:,None,None]
    out[1]=w@d.weighted(leg,prod,leg,prod,np.exp(-rates*h))/h
    tnodes=nodes(nt)
    for z,p in zip(*nodes(ns)):
        s=h*z
        parts=evaluator(s)
        J1,J2,K1,K2=first.pop()
        T=np.exp(-rates*(h-s))
        out[1]+=p*(w@d.weighted(J1,K2,leg,prod,T))
        out[2]+=p*(w@d.weighted(J2,K1,leg,prod,T))
        for v,u in zip(*tnodes):
            mu,v1,v2=moments(Y,parts,s,v*(h-s),mm)
            out[3:]+=2*p*(1-z)*u*(mu*mu+v1+v2)
    return out.T

def sample(rng,n,ns=3,nt=4,mm=4.5):
    return data(gaussian(rng,n),ns,nt,mm)

def check():
    """Reconstruct the polynomial in the 42 real observed coordinates."""
    old_m,old_q=d.m,d.q
    Y=gaussian(np.random.default_rng(903569),3)
    ids=ft.labels
    n=2*len(ids)
    assert n==42
    re=np.eye(n)
    u,v=np.triu_indices(n,1)
    design=np.vstack([np.zeros((1,n)),re,-re,re[u]+re[v]])
    z=(design[:,:n//2]+1j*design[:,n//2:])/np.sqrt(2.)
    for mm,s,t in [(4.5,.0002,.0036),(2.75,.0015,.001),(4.5,h,0.)]:
        d.m=mm
        d.q=d.k+mm
        _,o,e=d.drifts(Y)
        _,(a,b,c,g)=d.evolve(Y,o,e,s)
        G,H=np.stack([a,b],1),np.stack([g,c],1)
        np.testing.assert_allclose(prepare(Y,mm)(s),(G,H),atol=1.e-13)
        mu,v1,v2=moments(Y,(G,H),s,t,mm)
        V=-np.expm1(-2*ft.q*t)/ft.q
        x=(np.exp(-ft.q*t)[:,None]*Y)[:,None,:]+np.zeros((123,len(z),1))
        x[ids]+=np.sqrt(V[ids,None,None])*z.T[:,:,None]
        x[122-ids]=x[ids].conj()
        for parity in (0,1):
            Z=np.zeros((len(z),Y.shape[1]))
            for row in range(3):
                r=d.q[i[row,0]]
                p=d.q[j[row,0]]+d.q[l[row,0]]
                A=G[row,parity,:,None,:]*x[j[row]]*x[l[row]]
                B=H[row,parity,:,None,:]*x[i[row]]
                Z+=w[row]*(np.exp(-r*(h-s-t))*A-np.exp(-p*(h-s-t))*B).real.mean(0)
            plus,minus=Z[1:n+1],Z[n+1:2*n+1]
            l1=(plus-minus)/2
            l2=Z[1+2*n:]-plus[u]-plus[v]+Z[0]
            err=[Z[0]-mu[parity],(l1*l1).sum(0)-v1[parity],(l2*l2).sum(0)-v2[parity]]
            assert np.max(np.abs(err))<1.e-13
            assert np.max(np.abs(plus+minus-2*Z[0]))<1.e-13
    ns=5
    z,p=nodes(ns)
    wt,_,one,*_=d.data(Y,z*h)
    first_terms=np.einsum('z,i,zrik->kr',p,w,one)
    full=all_data(Y)
    np.testing.assert_allclose(full[:,0],wt,atol=1.e-13,rtol=1.e-13)
    np.testing.assert_allclose(full[:,1:3],first_terms,atol=1.e-13,rtol=1.e-13)
    np.testing.assert_allclose(full[:,3:],data(Y,ns=ns),atol=1.e-13,rtol=1.e-13)
    d.m,d.q=old_m,old_q
    np.testing.assert_allclose(data(Y),data(-Y),atol=1.e-14)
    print('independent 42-coordinate polynomial reconstruction passed')

if __name__=='__main__':
    check()
    n=int(sys.argv[1]) if len(sys.argv)>1 else 2048
    size=int(sys.argv[2]) if len(sys.argv)>2 else 32
    rng=np.random.default_rng(10919365)
    start=perf_counter()
    out=np.vstack([sample(rng,min(n-a,size)) for a in range(0,n,size)])
    print(n,size,'us/node',1.e6*(perf_counter()-start)/n)
    print('RMS odd, even, combined',np.sqrt(out.mean(0)),np.sqrt(out.sum(1).mean()))
    print('L2 squared terms',np.sqrt((out**2).mean(0)),np.sqrt((out.sum(1)**2).mean()))
