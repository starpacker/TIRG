"""Independent deterministic differentiation of the *averaged* gate, no draws."""
from pathlib import Path
import os,sys,ctypes as ct,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mh_gate'))
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import numpy as np
import space,bound
from fractions import Fraction as F
def test():
    lib,close=space.gcc(str(here/'probe.c'))
    try:
        data=ct.create_string_buffer(space.data())
        assert lib.plan_size()==len(data)-1
        lib.compare.argtypes=[ct.c_void_p]*3
        lib.compare.restype=None
        return run(data,lib)
    finally:close()
def run(data,lib):
    h=.001; a=1.858; g=13; n=g**3; var=2*h
    pts=np.moveaxis(np.indices((g,g,g)),0,-1).reshape(n,3)
    waves=np.array([k for k in pts if np.sum(np.where(k<=6,k,k-13)**2)<=9])
    waves=np.where(waves<=6,waves,waves-13)
    ks=np.array([t for t in waves if tuple(t)>tuple(-t)])
    angles=2*np.pi*pts@ks.T/g
    D=np.column_stack((np.ones(n),np.sqrt(2)*np.cos(angles),np.sqrt(2)*np.sin(angles)))
    assert np.max(abs(D.T@D/n-np.eye(123)))<1e-13
    f=1+9*np.sum(ks*ks,axis=1);Q=np.r_[1.,f,f]
    T=1-h*(Q+a); K=1+24*(h*Q**2/2*((1-h*Q)**2-1))**2;K[0]=.0625
    B=var*len(Q); C=var*sum(Q);H=var*sum(Q**2)
    P=D.T/n
    kernel=D@D[0]
    def sf(z):return np.rint(np.fft.fftn(z.reshape(g,g,g)).real/n)
    K2=sf(kernel**2);K3=sf(kernel**3)
    def conv(y,A):
        z=y.reshape(g,g,g,-1)
        return np.fft.ifftn(np.fft.fftn(z,axes=(0,1,2))*A[:,:,:,None],axes=(0,1,2)).reshape(y.shape)
    # Circular convolution is exact here. Only frequencies of m, t enter the contractions.
    def mean(X,Y):
        x=D@X;m=D@Y;t=m*m+B;u=m**3+3*B*m
        qm=D@(Q[:,None]*Y)
        g0=Q[:,None]*X+P@(x**3)/6
        parts=(Q[:,None]*Y)**2 - g0**2 + (P@u)**2/36
        mixed=(qm*u+3*C*t)/3+var*t*conv(t,K2)/4+var**2*m*conv(m,K3)/2
        delta=m**4+6*B*m*m+3*B**2-2*x*u+2*x**3*m-x**4
        # Constants H and K4 disappear upon differentiation.
        return h/4*(parts.sum(axis=0)+mixed.mean(axis=0))-delta.mean(axis=0)/24
    def point(x):
        xf=D@x; qx=Q*x;g0=qx+P@(xf**3)/6;m=x-h*g0
        # Complex-step simultaneous shift b in first argument and T*b in second.
        # FFT uses complex exponentials; do centered conjugate evaluation to avoid leakage.
        I=1j*1e-6*np.eye(123);R=T[:,None]*I
        mu=(mean(x[:,None]+I,m[:,None]+R)-mean(x[:,None]-I,m[:,None]-R)).imag/2e-6
        mn=np.sqrt((mu*mu/K).sum())
        y=D@m; q=D@(Q*m)
        a2=x@x;a4=np.mean(xf**4)
        PF=max(a,.5*np.sqrt(123*a4)-a)**2+15*(a*a-a*a2+a4/4)
        gauss4=lambda u,v:np.mean(u**4+6*u*u*v+3*v*v)**.25
        U=gauss4(y,B);V=gauss4(q,H);Z=gauss4(y-xf,B)
        D8=np.mean(y**8+28*y**6*B+210*y**4*B**2+420*y**2*B**3+105*B**4)**.5
        sd=h/2*(82**2+41*(11.75+11.10)*U**2+11.75*U*V+(5/12)*11.10*11.75*D8)
        sd+=.25*11.75*Z**2+.5*11.10*.084*U*Z
        py=.022361*(.4*np.sqrt(PF)+sd)+mn
        cr=float(bound.fee(*[F(float(v))for v in (a4**.25,np.linalg.norm(x),np.linalg.norm(qx),np.mean((D@qx)**4)**.25)]))
        got=np.empty(2,dtype='d')
        lib.compare(ct.addressof(data),x.ctypes.data,got.ctypes.data)
        assert abs(got[0]-cr)<1e-10 and abs(got[1]-py)<5e-9,(got,cr,py)
        return float(abs(cr-got[0])),float(abs(py-got[1])),round(py,8)
    e=np.eye(123)
    samples=[e[0]*0,e[0]*2,e[61]*.8,e[93]*1.2]
    for theta in (.12,.431,.913):
        samples.append(np.sin((np.arange(123)+1)**2*theta)*np.sqrt(2/Q))
    out=[point(x)for x in samples]
    print('max differences crude/narrow',max(x[0]for x in out),max(x[1]for x in out))
    return dict(narrow_8dp=[x[2]for x in out],modes=len(Q),cases=len(out))
if __name__=='__main__':
    rows=test()
    print(rows)
    dest=here/'checked.json'
    if '--write'in sys.argv:
        with dest.open('x')as fp:json.dump(rows,fp,indent=1);fp.write('\n')
    else:assert json.loads(dest.read_bytes())==rows
