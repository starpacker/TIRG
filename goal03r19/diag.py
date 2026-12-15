"""Duhamel pilot for continuous B at h=.004. Static Gaussian input only."""
import sys,os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'goal03r18'))
import fast as ft
import numpy as np

k,u,abc,c=ft.k,ft.u,ft.abc,ft.v
w=(c-c.sum())/2
h=.004
m=2.670105867352688
q=k+m
i=abc.T
j,l=np.roll(i,1,axis=0),np.roll(i,-1,axis=0)
pair0=.02*(k[l]+k[i]-k[j])
pair1=.02*(k[j]+k[i]-k[l])
uni=np.unique(i)
labels=np.arange(62)
a,b,mat=ft.a,ft.b,ft.mat
bins=np.unique(ft.code(u[a]+u[b]))
contact=bins.searchsorted(ft.code(u[labels]))
coefs=mat[contact]
f=(coefs.multiply(.01*(k[a]+k[b])[None,:])-coefs.multiply(.01*k[labels,None])).tocsr()
def diff(ids):
    z=ft.code(u[ids,None]-u[None,:])
    return np.unique(np.r_[bins,13**3-1-bins]).searchsorted(z)
diff62=diff(labels)
diff21=diff(ft.labels)
def full(x):return np.vstack((x,x[-2::-1].conj()))
def sym(z):
    # Expand selected legs to the original order.
    lab=np.searchsorted(ft.labels,np.minimum(i,122-i))
    return np.where(i[:,:,None]>61,z[lab].conj(),z[lab])
def cubic(x2,t,idx):
    return np.einsum('ij,kij->kj',t,x2[idx])
def drifts(x):
    xy=x[a]*x[b]
    x2=full(mat@xy)
    S=x2[len(x2)//2].real
    U=np.einsum('ij,ij->j',x2,x2.conj()).real
    wt=np.exp(.5*(ft.mass-1)*S-U/24)
    odd=(m-1)*x-full(cubic(x2,x,diff62))/6
    even=full(f@xy)
    return wt,odd,even

def rotate(x,d):return np.roll(x,d,axis=0)
def evolve(x,odd,even,s):
    # both parity branches for D, evaluated analytically at x and -x
    L=np.exp(-s*q)
    C=-np.expm1(-2*s*q)/q
    y=x*L[:,None]
    field=y[i]
    r=m-1-C.sum()/2
    yy=y[a]*y[b]
    y2=full(mat@yy)
    y2i=sym(y2[contact[ft.labels]]).conj()
    J1=r*field-sym(cubic(y2,y,diff21))/6
    J2=sym((f@yy)[ft.labels])
    d1=pair0*C[l]+pair1*C[j]
    d2=-(C[l]+C[j])/2
    def pairprod(v,z):return rotate(v,1)*rotate(z,-1)+rotate(z,1)*rotate(v,-1)
    K1=pairprod(J2,field)+d1[:,:,None]*field.conj()
    K2=pairprod(J1,field)+d2[:,:,None]*y2i
    def deriv(v):
        # Derivatives of the even and odd drift in direction v.
        vt=v[i]
        yz=y[a]*v[b]+v[a]*y[b]
        dJ1=r*vt-.5*sym(cubic(y2,v,diff21))
        dJ2=sym((f@yz)[ft.labels])
        dK1=pairprod(J2,vt)+pairprod(dJ2,field)+d1[:,:,None]*vt.conj()
        dK2=pairprod(J1,vt)+pairprod(dJ1,field)+d2[:,:,None]*sym(coefs[ft.labels]@yz).conj()
        return dJ1,dJ2,dK1,dK2
    a1,a2,a3,a4=deriv(L[:,None]*odd)
    b1,b2,b3,b4=deriv(L[:,None]*even)
    return (J1,J2,K1,K2),(a1+b2,a2+b1,a3+b4,a4+b3)

def grouped(x):
    # Average the 24 triplets first for each fixed i.
    out=[]
    for row,t in zip(x,i):
        n=len(np.unique(t))
        r=row[t.argsort()].reshape(n,-1,row.shape[-1])
        out.append(r.mean(1))
    return out
def squares(odd,even):
    e=[];o=[];a=[];b=[]
    for x,y in zip(grouped(odd),grouped(even)):
        e.append((np.abs(x)**2+np.abs(y)**2).mean(0))
        o.append(2*(x*y.conj()).real.mean(0))
        a.append((np.abs(x)**2).mean(0))
        b.append((np.abs(y)**2).mean(0))
    return np.stack([e,o,a,b],axis=0)
def weighted(proj1,proj2,leg,prod,E):
    return ((E[0]*prod*proj1-E[1]*leg*proj2).real.mean(1))
def data(x,sgrid):
    wt,odd,even=drifts(x)
    leg=x[i]
    prod=x[j]*x[l]
    sq=np.array([[(np.abs(y)**2).mean(0) for y in grouped(t)] for t in (prod,leg)])
    z1=q[i[:,0]]
    z2=q[j[:,0]]+q[l[:,0]]
    rates=np.array([z1,z2])[:,:,None,None]
    free=weighted(leg,prod,leg,prod,np.exp(-rates*h))/h
    one=[];two=[];same=[];terms=[]
    for s in sgrid:
        (J1,J2,K1,K2),(G1,G2,H1,H2)=evolve(x,odd,even,s)
        T=np.exp(-rates*(h-s))
        V=-np.expm1(-rates*(h-s))/rates
        one.append(np.stack([free+weighted(J1,K2,leg,prod,T),weighted(J2,K1,leg,prod,T)]))
        two.append(np.stack([squares(G1,G2),squares(H1,H2)]))
        terms.append(np.stack([[np.real(prod*G1).mean(1),np.real(prod*G2).mean(1)],[-np.real(leg*H2).mean(1),-np.real(leg*H1).mean(1)]]))
        same.append(np.stack([weighted(G1,H2,leg,prod,V),weighted(G2,H1,leg,prod,V)]))
    bracket=[]
    for jj,ll,ii in zip(j,l,i):
        # One conditional bracket per fixed single-leg index.
        d=24//len(np.unique(ii))
        t=(np.abs(x[jj])**2+np.abs(x[ll])**2)[ii.argsort()]
        br=2*t.reshape(-1,d,x.shape[1]).sum(1)/d**2
        bracket.append(np.stack((br.mean(0),(br**2).mean(0))))
    return wt,sq,np.stack(one),np.stack(two),np.stack(same),np.stack(bracket),np.stack(terms)
def pilot(n,sgrid):
    rng=np.random.default_rng(90319276)
    parts=[]
    for offset in range(0,n,32):
        size=min(n-offset,32)
        z=rng.normal(size=(size,123))
        z[:,61]*=np.sqrt(2)
        x=np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61],z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))/np.sqrt(2*ft.q)
        parts.append(data(x.T.copy(),sgrid))
    return tuple(np.concatenate(t,axis=-1) for t in zip(*parts))

def report(nodes,weight,wt,sq,one,two,same,bracket,terms):
    wt=wt/wt.sum()
    def rms(z):return np.sqrt(z*z@wt)
    def upper(z,eu=.225,ev=.468):
        p,t=z[:2]
        a=p@wt
        return a+eu*rms(p-a[...,None])+ev*rms(t)
    def lower(V,eu=.199,ev=.443):
        a,b=V
        mu=b@wt
        return np.array([mu,eu*rms(b-mu),ev*rms(a),mu-eu*rms(b-mu)-ev*rms(a)])
    first=np.einsum('j,jrik->rik',weight,one)
    print('lag',h,'m',m,'n',len(wt),'weights',w)
    result=lower(np.einsum('i,rik->rk',w,first))
    print('one center, even, odd, margin',result)
    qs=q[i[:,0]]
    rates=np.stack([qs,qs.sum()-qs])
    costs=[];cross=[];inc=[];local=[]
    t0=upper((sq,0*sq),.199,.443)
    c1,c2=(bracket@wt).T
    budget=np.stack([c1+.225*2*np.sqrt(c2),np.full(3,2+.225*np.sqrt(8))])
    print('increment rate budget',budget)
    tau,tweight=np.polynomial.legendre.leggauss(4)
    for s,term,con,pieces in zip(nodes,two,same,terms):
        print('s',s,'L2 gamma then pi; rows G odd,G even,H odd,H even')
        norms=term[:,2:].reshape(4,3,-1)
        print(np.round(np.column_stack([np.sqrt(norms.mean(-1)),np.sqrt(norms@wt)]),8))
        t1=np.stack([upper(z) for z in term])
        clock=-np.expm1(-rates*(h-s))/rates
        costs.append(clock*np.sqrt(t0*t1))
        # For e^(-r*(h-s-t)), bound by 1 only on the increment term.
        inc.append((2/3)*(h-s)**1.5*np.sqrt(budget*t1))
        sim=np.einsum('i,rik->rk',w,con)
        cross.append(sim)
        V=[]
        for t in (h-s)*(1+tau)/2:
            coeff=w*np.exp(-rates*(h-s-t))
            V.append(lower(np.einsum('ai,arik->rk',coeff,pieces),.225,.468))
        local.append((h-s)/2*(tweight@np.stack(V)))
    price=np.einsum('j,jai->ai',weight,costs)
    total=price.sum(0)@abs(w)
    print('D2 price by unweighted leg',price,'weighted',total,'net',result[-1]-total)
    mean=np.einsum('j,jrk->rk',weight,cross)
    print('same-time integrated foil mean,even,odd,lower',lower(mean,.225,.468))
    print('same-time RMS by node',np.stack([rms(t) for t in cross]))
    incr=np.einsum('j,jai->ai',weight,inc)
    itotal=incr.sum(0)@abs(w)
    # A separate upper envelope on same-time cost needs L2 of each t-integrand.
    print('increment charge',incr,'weighted',itotal)
    joint=weight@np.stack(local)
    print('same-time pointwise-t center,even,odd,margin',joint,'net with increments',result[-1]+joint[-1]-itotal)
    print('diagnostic only, no dynamic samples')

def check():
    """FFT check with a different representation and exact polynomial stencil."""
    rng=np.random.default_rng(10285120)
    raw=rng.normal(size=(3,123))
    raw[:,61]*=np.sqrt(2)
    x=(np.column_stack((raw[:,:61]+1j*raw[:,62:],raw[:,61],raw[:,:61][:,::-1]-1j*raw[:,62:][:,::-1]))/np.sqrt(2*ft.q)).T.copy()
    space=lambda z:ft.local.space(z.T)
    spec=lambda z:ft.local.spec(z).T
    def drift(z,B):
        y=space(z)
        return B*z-spec(y**3)/6+.01*(2*spec(y*space(k[:,None]*z))-k[:,None]*spec(y*y))
    for signal in (x,-x):
        wt,o,e=drifts(signal)
        R=drift(signal,m-1)
        np.testing.assert_allclose(o+e,R,atol=1.e-12)
        for s in (0.,.0015,h):
            A=np.exp(-s*q)
            C=(1-A*A)/q
            def formula(z):
                y=A[:,None]*z
                J=drift(y,m-1-C.sum()/2)
                out=J[j]*y[l]+J[l]*y[j]
                yy=spec(space(y)**2)
                for p,t in ((j,l),(l,j)):
                    out+=C[t,None]*(.02*(k[t]+k[i]-k[p])[:,:,None]*y[122-i]-.5*yy[122-i])
                return np.stack([J[i],out])
            (J1,J2,K1,K2),(G1,G2,H1,H2)=evolve(signal,o,e,s)
            np.testing.assert_allclose(formula(signal),np.stack([J1+J2,K1+K2]),atol=1.e-12)
            eps=.04
            f0=lambda t:formula(signal+t*eps*R)
            ds=(f0(-2)-8*f0(-1)+8*f0(1)-f0(2))/(12*eps)
            np.testing.assert_allclose(ds,np.stack([G1+G2,H1+H2]),atol=1.e-11,rtol=1.e-11)
    print('FFT and directional stencil passed')
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 8192
    if len(sys.argv)>2:m=float(sys.argv[2]);q=k+m
    check()
    p,weight=np.polynomial.legendre.leggauss(3)
    nodes=(1+p)*h/2
    values=pilot(n,nodes)
    report(nodes,weight/2,*values)
