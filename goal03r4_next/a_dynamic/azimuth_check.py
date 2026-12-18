"""Independent dense FFT and physical proposal checks on an exact hidden-angle pair."""
from azimuth import H,arc,here
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from math import pi,exp,sqrt
from scipy.fft import fftn,ifftn
modes=np.asarray(H.modes)
h=.001
q=1+9*(modes*modes).sum(1)
def array(k):return np.asarray([complex(*k[t]) for t in H.modes])
def forces(x):
    ind=tuple(modes.T)
    def physical(c):
        a=np.zeros((14,14,14),complex)
        a[ind]=c
        v=ifftn(a,norm='forward',workers=1)
        assert abs(v.imag).max()<1e-12
        return v.real
    def back(v):return fftn(v,norm='forward',workers=1)[ind]
    f=physical(x)
    g=q*x+back(f**3)/6
    B=back(sum(physical(x*3j*j)**2 for j in modes.T))
    return np.vdot(x,q*x).real/2+np.mean(f**4)/24,x-h*g,B,1e-7*np.vdot(B,B).real
def transform(x,t):return x*np.exp(1j*t*modes[:,2])
def pair(a,b):
    return np.vdot(a,b).real
def values(x,y,o):
    V,m,F,A=forces(x);W,n,G,B=forces(y)
    e=y-m;l=x-n
    return np.asarray([o-pair(e,e)/(4*h),o+V-W-pair(l,l)/(4*h),.01*pair(F,e),.01*pair(G,l)])
def polyconv(z):
    x=1.
    for j in range(210,0,-1):x=1.+z*x/j
    return x
def main():
    f,b,c,A,B,shift=arc()
    x,y=array(f),array(b);o=float(shift)
    V,m,F,a=forces(x);W,n,G,d=forces(y)
    assert abs(a-float(A))<5e-14 and abs(d-float(B))<5e-14
    def coeff(t):
        e=transform(y,t)-m
        l=x-transform(n,t)
        return np.asarray([o-pair(e,e)/(4*h),o+V-W-pair(l,l)/(4*h),.01*pair(F,e),.01*pair(transform(G,t),l)])
    p=np.asarray(c,float)
    diff=[]
    for t in np.linspace(-pi,pi,51):
        val=values(x,transform(y,t),o)
        aff=p@np.array([1.,*[v for j in range(1,4) for v in (np.cos(j*t),np.sin(j*t))]])
        diff.append(np.max(abs(val-aff)))
        diff.append(np.max(abs(val-coeff(t))))
        assert np.max(abs(values(x,transform(y,t),o)-values(transform(x,-t),y,o)))<1e-10
    print('static, 51 full 14^3 FFTs and trig consistency',max(diff))
    assert max(diff)<1e-10
    def gate(t):
        e,f,*_=coeff(t)
        return e-f
    def moments(t):
        v,w,s,r=coeff(t)
        g=exp(v)
        accept=exp(min(v,w))
        a0=exp(min(0.,w-v))
        reject=g*(1-a0)
        l,m=polyconv(s),polyconv(-s)
        u,z=polyconv(r),polyconv(-r)
        return np.array([g,g*l,g*m,accept,accept*l,accept*m,accept*u,accept*z,accept*sqrt(l*u),accept*sqrt(m*z),reject*l,reject*m])/(2*pi)
    eq=np.linspace(-pi,pi,201)
    nodes=[brentq(gate,a,b) for a,b in zip(eq,eq[1:]) if gate(a)*gate(b)<0]
    vals,err=quad_vec(moments,-pi,pi,points=nodes+[0.],epsrel=1e-12,epsabs=1e-14)
    print('roots',nodes,'estimated numerical tolerance',err)
    saved=(here/'azimuth.txt').read_text('utf8').split('angular interval data\n')[1].splitlines()
    ref=[float(z.split('[',1)[1].split(',')[0]) for z in saved[:10]]
    delta=np.max(abs(vals[:10]-ref))
    print('moments',vals)
    print('max reference discrepancy',delta,'direct rejected discrepancy',np.max(abs(vals[10:]-vals[1:3]+vals[4:6])))
    assert delta<1e-12 and np.max(abs(vals[10:]-vals[1:3]+vals[4:6]))<1e-12
    mask=lambda v:np.exp(1j*(modes@v))
    # Camera characters of the relevant shifts.
    u=mask(np.array([pi,0.,0.]))
    for k in ((1,0,0),(1,1,0),(1,2,0),(2,1,0)):
        j=H.modes.index(k)
        assert transform(x,.769)[j]==x[j]
        assert abs(-u[j]-(-1 if k==(2,1,0) else 1))<1e-13
    print('A-even and B-allowed signs agree')
if __name__=='__main__':main()
