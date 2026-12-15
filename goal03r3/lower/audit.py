"""Cross-check static field contractions without any innovation draws."""
from pathlib import Path
import hashlib
from itertools import product
from math import prod,factorial
import numpy as np
import odd as o
from cert import entries

def direct(X):
    # Positive real grid maps, no FFT, conjugate Fourier indexing.
    h=.001
    w=.002
    k=o.k
    q=1+k
    n=len(X)
    r=np.array(list(product(range(20),repeat=3)))
    A=np.exp(2j*np.pi/20*(r@o.u.T))
    arr=lambda a:(A@a).real
    proj=lambda a:A.conj().T@a/len(A)
    x=arr(X)
    G=q*X+proj(x**3)/6
    f=.18*sum(arr((1j*t)*X)**2 for t in o.u.T)
    F=proj(f)
    f=arr(F)
    M=X-h*G
    delta=h*F
    y=arr(M)
    z=y-x
    t=arr(delta)
    Qy=arr(q*M)
    Qf=arr(q*F)
    # Integrate drive displacement by polynomial moments (not quadrature).
    B0=np.mean(f*(x*(z*z+t*t/3)/(2*h)+(z**3+z*t*t)/(3*h)
            -arr(q*q*M)-((y*y+t*t/3)*Qy+2*h*y*t*Qf/3)/2)-Qf*(y**3+y*t*t)/6)
    B1=proj(f*((y*z+t*t/3)/h-y*Qy-h*t*Qf/3)-Qf*(y*y+t*t/3)/2)-q*q*F-q*proj(f*(y*y+t*t/3))/2
    # Quadratic kernel as an unsymmetrized dense matrix first.
    D=f*((x/2+z)/h-Qy/2)-Qf*y/2
    E=-f*y
    H=(A.T@(D[:,None]*A)+(A.T@(E[:,None]*A))*q)/len(A)
    H=(H+H.T)/2
    # Cubic kernel by individual ordered triples.
    lookup={(int(a),int(b),int(c)):i for i,(a,b,c) in enumerate(o.u)}
    V=np.zeros((19,19,19),complex)
    for a,j in lookup.items(): V[a]=F[j]
    u=o.u
    sums=u[:,None,None,:]+u[None,:,None,:]+u[None,None,:,:]
    T=V[tuple((-sums).transpose(3,0,1,2))]
    T*=1/(3*h)-(1+9*np.sum(sums*sums,axis=3))/6-(q[:,None,None]+q[None,:,None]+q[None,None,:])/6
    diag=np.diag(H[:,::-1]).real
    L0=B0+w*sum(diag)
    # Kernel convention positive modes -> reversed linear Fourier array.
    L1=B1+3*w*np.einsum('iij->j',T[:,::-1,:])[::-1]
    sq=lambda u:np.sum(abs(u)**2)
    B2=L0**2+w*sq(L1)+2*w*w*sq(H)+6*w**3*sq(T)
    U=abs(y)+abs(t)
    def ep(p):
        vals=[np.ones_like(U),U]
        for j in range(2,p+1):vals.append(U*vals[-1]+(j-1)*n*w*vals[-2])
        return vals[-1]
    fifth=(np.mean(f*f*np.sqrt(ep(8)))*np.mean(np.sqrt(ep(12))))**.5/12
    W=np.exp(np.mean(x*x/2-x**4/24))
    out=[]
    for v in [9,18,45]:
        idx=k==v
        d=np.sum(idx)
        inner=lambda a,b:np.vdot(a[idx],b[idx]).real/d
        B=2*inner(M,delta)
        C=inner(M,M)+inner(delta,delta)-inner(X,X)+w
        BC=L0*C+2*w*inner(M,L1)+2*w*w*diag[idx].mean()
        R=B*B+4*w*inner(delta,delta)/d
        C2=C*C+4*w*inner(M,M)/d+2*w*w/d
        D0=1.e6*h*h*BC/4
        a=1.e6*h*h*C2**.5/4
        out.append([W,abs(1.e6*B+D0),a*(B2**.5+2*fifth),1.e12*R,1.e6*B,D0,a*B2**.5,2*a*fifth])
    return np.array(out)

def check():
    path=Path(__file__).with_name('static.npz')
    print('static SHA256',hashlib.sha256(path.read_bytes()).hexdigest())
    data=np.load(path)['base']
    rng=np.random.default_rng(86530273419)
    x=o.gaussian(rng,len(data))
    picks=[0,int(np.argmax(data[:,2,3])),int(np.argmax(data[:,0,2]))]
    a=np.array([direct(x[j]) for j in picks])
    b=data[picks]
    test=lambda z:(*entries(z),z[:,:,0]*z[:,:,2])
    e=max(abs(x-y).max() for x,y in zip(test(a),test(b)))
    print('indices, max test disagreement',picks,e)
    assert e<1.e-8
    np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-9)
    c=o.evaluate(-x[picks],level=None)
    c[:,:,4:6]*=-1
    np.testing.assert_allclose(c,b,rtol=1.e-10,atol=1.e-9)
def jointcheck():
    path=Path(__file__).with_name("joint.npz")
    print('joint SHA256',hashlib.sha256(path.read_bytes()).hexdigest())
    data=np.load(path)['base']
    x=o.gaussian(np.random.default_rng(91020163231),len(data))
    picks=[0,int(np.argmax(data[:,3])),int(np.argmax(abs(data[:,9])))]
    def extra(X):
        r=np.array(list(product(range(10),repeat=3)))
        A=np.exp(2j*np.pi/10*(r@o.u.T))
        T=np.mean(prod((A[:,o.k==k]@X[o.k==k]).real for k in [9,18,45]))/24
        return np.r_[direct(X)[2],X[61].real/.6,T/.0018]
    a=np.array([extra(x[j]) for j in picks])
    b=data[picks]
    np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-9)
    def test(z):
        V=np.column_stack([(z[:,4]+z[:,5])/7,z[:,8:10]])
        f=10/(10+z[:,3]/49)
        neg=9*f*(z[:,2]/7)**2
        M=(.9*f[:,None,None]*V[:,None,:]*V[:,:,None]-neg[:,None,None]*np.diag([1.,0.,0.]))/(1+neg+.04*(V*V).sum(1))[:,None,None]
        return z[:,0,None,None]*M
    e=abs(test(a)-test(b)).max()
    print('joint indices, max test disagreement',picks,e)
    assert e<1.e-8
if __name__=='__main__':
    check()
    jointcheck()
