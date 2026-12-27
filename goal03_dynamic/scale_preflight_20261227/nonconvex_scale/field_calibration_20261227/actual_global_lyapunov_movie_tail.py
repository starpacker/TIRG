"""Analytic actual finite-activity confining moment and five-frame detector tail upper.
Rational conservative parameter arithmetic, no acquired observations or stationary samples."""
from fractions import Fraction as F
from math import ceil,log,exp,sqrt
from pathlib import Path
import json
from static_drift_moment_diagnostic import PARAM,FieldStrang,H,NOISE
HERE=Path(__file__).parent
def upper_q(x,d=10**9):return F(ceil(float(x)*d+1),d)
def ceil_log2(x):
    if x<=1:return 0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if F(2)**k<x:k+=1
    return max(0,k)
def bisection_root(A,B,k):
    lo=F(0);hi=F(1)
    while k*hi*hi-B*hi-A<0:hi*=2
    for _ in range(80):
        m=(lo+hi)/2
        if k*m*m-B*m-A>=0:hi=m
        else:lo=m
    return hi
def main(R):
    r,H0=PARAM[R];M=FieldStrang(R,r,0.,H).model;N=M.N;K=int(M.K.max());h=upper_q(abs(H0));minus_r=upper_q(max(0,-r));u=F(R,3);g2=F(12,10000*R)+F(1,10**16)
    # g² = .0012/R; add outward margin covering stored floating coefficient.
    kap=u/3-g2*K/4;assert kap>0;A=2*N+h;B=2*minus_r+h
    Er=bisection_root(A,B,kap);Er2=(A+B*Er)/kap
    # V=exp(theta R^2), R=norm². A(x)=positive coefficients x²,x³,x⁴ minus delta x⁶, x=sqrt R.
    theta=kap/16;delta=2*kap-16*theta;A2=4*N+8;A3=4*h;A4=4*minus_r
    def pol(x):return A2*x*x+A3*x**3+A4*x**4-delta*x**6
    step=F(1,20);x0=step
    while pol(x0)>-1:x0+=step
    # ratio A(x)/x^6 monotonically decreases, outside x0 A<=-1.
    assert pol(x0)<=-1
    lM=F(0);x=F(0);count=0;nzero=0;ln2=F(693148,1000000)
    while x<x0:
        y=min(x+step,x0);P=A2*y*y+A3*y**3+A4*y**4-delta*x**6+1
        if P>0:lM=max(lM,theta*y**4+ceil_log2(P)*ln2)
        else:nzero+=1
        x=y;count+=1
    # rigorous log upper E e^{theta R²}, rational. Tail bound P(R>L) ≤ exp(logM−theta L²).
    # normalized detector movie real d_y=30, each complex camera variance NOISE.
    c=upper_q(max(2/float(v) for v in NOISE.values()));d=30;nframe=5
    out=[]
    for L in (60,80,100,120,160,200):
      for s in (16,20,24):
        # Use stable logs. Numerical display bounds not asserted as exact rational; analytic formula is.
        p1=min(1.,exp(max(-745,float(lM-theta*L*L))));pa=min(1.,nframe*p1)
        pb=min(1.,exp(-s*s/4+d/2*float(ln2)));gb=d*min(1.,exp(-s*s/4+(d+2)/2*float(ln2)))
        EZ=float(nframe*c*Er);Ztail=float(nframe*nframe*c)*sqrt(float(Er2)*p1)
        # detector noise independent of latent paths; E G²=d. Union bound on event R_i>L or ||G||>s.
        # For sharper tail cap by total expected signal second moment.
        Ztail=min(Ztail,EZ)
        KLtail=Ztail+EZ*pb+d*pa+gb+.5*EZ*min(1.,pa+pb)
        out.append(dict(L=L,s=s,whitened_movie_radius=sqrt(float(nframe*c*L))+s,latent_single_tail_upper=p1,gaussian_tail_upper=pb,KL_tail_upper_nat=KLtail))
    rec=dict(R=R,scope='theorem constants for true stationary unbounded active diffusion; no empirical physical sampling. Tail upper assumes Gaussian detector as frozen and translation invariant steady state; not compact-core or A/B comparison.',parameters=dict(N=N,Kmax=K,h_upper=str(h),minus_r_upper=str(minus_r),u=str(u),g2_upper=str(g2),kappa_lower=str(kap),theta=str(theta)),moments=dict(ER_upper=float(Er),ER2_upper=float(Er2),log_E_exp_theta_R2_upper=float(lM),log_E_exp_exact_rational=str(lM),x0=float(x0),interval_count=count),tail=out)
    (HERE/f'R{R}_actual_global_lyapunov_movie_tail.json').write_text(json.dumps(rec,indent=2)+'\n');print(R,rec['moments'],[(o['L'],o['whitened_movie_radius'],o['KL_tail_upper_nat'])for o in out if o['s']==20],flush=True)
if __name__=='__main__':
    for R in (3,4,5):main(R)
