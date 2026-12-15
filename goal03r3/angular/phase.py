"""Positive interval sums. No draws, no trajectories."""
from mpmath import iv
import numpy as np
from pathlib import Path
iv.dps=36
R=iv.mpf
V=np.load(Path(__file__).resolve().parents[2]/"out/steady/anchor.npz")["var"]
assert all(V>[.000747,.000438,.000223])
rho=R(".00747")
def damp(n,s):
    r=R(n)/2
    return (1+r*rho/s)**(-r)
def band(K,L):
    # f(n)=(n/2) log(1+n rho/(2L)); outward geometric sum
    b=R(K+1)*rho/(2*L)
    r=iv.exp(-(iv.log(1+b)+b/(1+b))/2)
    return 2*damp(K+1,L)/(1-r)
hit3=R('1.43e-10')
hit14=iv.exp(14)*iv.sqrt(R('4.26e-51'))
def scalar(h):
    # exp coupling across time; X0=0 upper bin uses right endpoint.
    t=R(0)
    for a,b,step in [(0,10,100),(10,100,10),(100,160,1)]:
        du=1/R(step)
        for i in range(a*step,b*step):
            s=R(i+1)/step
            c=damp(h,s)**3*damp(3*h//2,s)**2
            t+=c*c*iv.exp(-s)*(iv.exp(du)-1)
    r=iv.sqrt(t+iv.exp(-160))
    return r,min(R('.422')*r+2*hit3,iv.exp(14)*r+2*hit14)
def certificate():
    for h in (10,30,60,90,120,150,180,240,300,400):
        r,u=scalar(h)
        print('h, RMS, signed',h,r.b,u.b,flush=True)
    # Good is latent, based on L and radius. Clock-active prefix changed after trigger.
    for K in (1400,1600,1800,2000):
        L=R(120)
        z=band(K,L)
        bad=hit14+iv.exp(14)*iv.sqrt(15*iv.exp(-L))
        error=bad+(1+z)**15-1
        print('K per phase / bad / tail / L1 / marginal perspective upper paid',K,bad.b,z.b,error.b,(486*error).b)
        if K==2000:assert error<R('2e-19')
        if K==2000:
            for r in [3,11,31]:
                C=(R(r+1)/(r-1))**15
                gap=(1+C)*error+C*R('3.9e-18')
                print('N54 VPP max index / tensor norm / both cameras gap upper / 486*gap',r*K-1,C.b,gap.b,(486*gap).b)
                if r==31:assert gap<R('1.08e-17')
if __name__=='__main__':certificate()
