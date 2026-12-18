"""Rotating Gaussian and phase/fibre-gap controls for positive mesh compression."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from mpmath import iv
from mesh import R,alias,radius,transfer
iv.dps=66

def solve(A,B):
    n=len(A)
    piv=[list(x)+list(y) for x,y in zip(A,B)]
    for i in range(n):
        piv[i]=[x/piv[i][i] for x in piv[i]]
        for j in range(n):
            if i!=j:piv[j]=[v-piv[j][i]*u for u,v in zip(piv[i],piv[j])]
    return np.array([row[n:] for row in piv],dtype=object)
def gaussian(spin):
    # Conditional grid, centered on y_2. Rotate to independent real AR(1) processes.
    I=np.eye(2,dtype=int)
    J=np.array([[0,-1],[1,0]]) if spin else I
    rot=[np.linalg.matrix_power(J,(k-2)%4) for k in range(5)]
    rho=F(4,5)
    A=np.block([[rho**abs(i-j)*(rot[i]@rot[j].T) for j in range(5)] for i in range(5)])
    # Unit complex noise power.
    A+=np.eye(10,dtype=int)*F(1,2)
    ix=np.arange(10).reshape(5,2)[::-1].ravel()
    B=A[ix][:,ix]
    KL=(np.trace(solve(B,A))-10)/2
    assert (KL>0)==spin
    L=10
    eta=float(alias(L,8).b)
    b=np.pi/(2*np.sqrt(L))
    e=2*np.exp(-L)/(1-np.exp(-3*L))
    n=8
    grid=np.arange(-n,n+1)
    labels=np.array(list(product(grid,repeat=2)))
    cov=np.array([[.8**abs(i-j) for j in range(5)] for i in range(5)])
    cov+=np.diag([.25,.25,.5,.25,.25])
    prec=np.linalg.inv(cov)
    norm=(2*np.pi)**(-2.5)/np.sqrt(np.linalg.det(cov))
    c=np.array([.5,0.])
    # Shift corresponding to y2 is rotated into the scalar coordinates.
    def calc(d):
        shift=[(r.T@c)[d] for r in rot]
        left=labels*b+shift[1::-1]
        right=labels*b+shift[3:]
        z=np.empty((len(left),len(right),5))
        z[:,:,:2]=left[:,None,::-1]
        z[:,:,2]=c[d]
        z[:,:,3:]=right
        coef=norm*np.exp(-.5*((z@prec)*z).sum(-1))*(b/(1+e))**4
        def evaluate(Y):
            y=np.array([(r.T@t)[d] for r,t in zip(rot,Y)])
            assert y[2]==c[d]
            f=lambda x:np.exp(-2*(x*x).sum(1))*2/np.pi
            return f(left-y[1::-1])@coef@f(right-y[3:])
        return evaluate
    x,y=calc(0),calc(1)
    test=np.array([[.21,-.05],[.73,.15],c,[-.28,.44],[.33,-.1]])
    direct=np.array(A,dtype=float)
    inv=np.linalg.inv(direct)
    den=(2*np.pi)**5*np.sqrt(np.linalg.det(direct))
    ratios=[]
    for Y in (test,test[::-1]):
        t=Y.ravel()
        p=np.exp(-.5*t@inv@t)/den
        r=x(Y)*y(Y)/p
        ratios.append(r)
        assert 1-eta<r<1
    print('Gaussian spin',spin,'KL exact',KL,'pointwise positive mesh ratios, uniform infinite lower',ratios,1-eta)
def phase(n,t):
    a=iv.exp(-t)*t**(R(n)/2)*iv.gamma(1+R(n)/2)/iv.gamma(1+n)
    z=a
    for j in range(7800):
        a*=t*(1+j+R(n)/2)/((1+j)*(1+j+n))
        z+=a
    return z.a
def pulse():
    # Use .000748 after optional extra smoothing in the witness only.
    v=R('.000748')
    # Max pair displacement 4, plus the explicitly paid lifted-radius event.
    L,w=46,178
    delta=27*iv.exp(-R(w))+R('1e-100')
    eta,hi,lo,sq=transfer(L,delta)
    err=delta+eta
    n,rank=radius([[R(4)]*3]*2,L,w)
    print('stress only, indices',n,'rank bound',rank,'L1 error',float(err.b))
    for h,power in ((30,'.2'),):
        k=[h]*3+[-3*h//2]*2
        assert sum(k)==0 and k[::-1]!=k and k[::-1]!=[-j for j in k]
        t=R(power)/v
        orig=R('.05')*phase(h,t)**3*phase(3*h//2,t)**2/4
        # Difference of witness means against the untilted law.
        assert orig-2*err>R('2.26e-5')
        print('degree',sum(map(abs,k))-1,'phase pair, retained mean gap lower',float((orig-2*err).a))
    for n,r in ((90,'2'),(28,'.8')):
        t=R(r)**2/v
        M=phase(n,t)
        miss=2*iv.exp(-(R(r)-R('.3'))**2/v)
        signal=R('.001')*(R('.2')*M**2/4-miss-2*R('1e-100'))
        second=R('.001')/4+iv.exp(-R('.18')/v)
        # One-sided mesh, second moment can only decrease.
        Jlow=2*(signal-err)**2/second
        assert signal>2*err and Jlow>R('4.397e-6')
        print('degree',2*n-1,'fiber mean gap lower, J lower',float((signal-2*err).a),float(Jlow.a))
if __name__=='__main__':
    assert __debug__
    for spin in [False,True]:gaussian(spin)
    pulse()
