"""Exponential-tail tilted Gaussian Wick moment price for localized true score."""
from local_score_tail import *
def affine_norm(rank,p,s,dd,mu):
    # exact outward norm of original Wick variate after affine Gaussian change;
    # Frobenius contraction and scalar/vector Gaussian hypercontractivity.
    y=root(F(p-1),2)*s;res=F(0)
    for d,e in enumerate(rank):
        if not e:continue
        nrm=root(e/F(factorial(d)),2)
        for r in range(d+1):
            for a in range((d-r)//2+1):
                j=d-r-2*a
                fac=F(factorial(d),factorial(r)*factorial(a)*factorial(j)*2**a)
                res+=nrm*fac*root(F(factorial(r)),2)*y**r*dd**a*mu**j
    return res
def tilt(t):
    den=[1-2*t*ai/qi for ai,qi in zip(a,q)];assert min(den)>0
    M=exp_upper(t*b*b/40/(1-t/(20*m)))*root(1/F(__import__('functools').reduce(lambda x,y:x*y,den,F(1))),2)
    s=root(max(1/d for d in den),2)
    dd=root(sum((1/d-1)**2 for d in den),2)
    mu=2*t*b/40/(m-t/20)*root(m,2)
    return M,s,dd,mu
pars=[]
for t0 in [1,1.5,2,2.5,3,3.5,4,4.5,5,5.25,5.5,5.75]:
    t0=F(str(t0));M,s,dd,mu=tilt(t0)
    pp=affine_norm(P,8,s,dd,mu);fp=affine_norm(FF,8,s,dd,mu)
    f6=affine_norm(FF,6,s,dd,mu);f2=affine_norm(FF,2,s,dd,mu);rp=affine_norm(R,4,s,dd,mu)
    pars.append((t0,M,pp,fp,f6,f2,rp))
rows=[]
for R0 in [2.5,3.,3.5,4.,4.5,5.,5.5,6.,6.5,7.]:
    R0=F(str(R0));w=F(1,2);opts=[]
    for t0,M,pp,fp,f6,f2,rp in pars:
        E=min(F(1),M/exp_lower(t0*R0*R0))
        E4=root(E,4);E316=root(E**3,16);E2=root(E,2)
        Rt=root(Z,4)*rp*E4
        # log r>=0: r log² r<=16 r^(5/4), Holder on r² and moment of F.
        # q=2/(1-a)=8/3, F L^(16/3) <= F L6.
        logtailF=4*root(Z**5,16)*(1+f6)*E316+(1+f2)*E2
        logtail=4*root(Z**5,16)*E316+E2
        polyF=root(Z,4)*pp*(1+fp)*E4;poly=root(Z,4)*pp*E4
        Bt=2/w*(logtailF+polyF);Ct=2/w*(logtail+poly)
        AA=(Rt+Bt+root((Rt+Bt)**2+4*Rt*Ct,2))/2
        err=AA+Rt/2
        opts.append((err,t0,E,Rt,Bt,AA))
    er,t0,E,Rt,Bt,A0=min(opts)
    rows.append(dict(cut_start=float(R0),cut_end=float(R0+w),t=float(t0),tilted_Markov=float(E),R0_tail=float(Rt),log_ratio_form_tail=float(Bt),score_tail=float(A0),centered_score_error_tail=float(er),exact_error_tail=str(er)))
out=dict(scope='strict analytic tilted Gaussian Wick transfer in localized actual stationary score estimate, no camera KL',rows=rows,quadrature_tilts=[float(r[0])for r in pars])
(here/'tilted_score_tail.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
