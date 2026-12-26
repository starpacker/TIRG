"""Separate mean-mode/nonzero-mode cutoff for true score and modeled drift tail."""
from tilted_score_tail import affine_norm
from local_score_tail import *
def tilted(t,zero):
    alpha=[F(1)if (k==0)==zero else F(0)for k in K]
    den=[1-2*t*ai/qi for ai,qi in zip(alpha,q)];assert min(den)>0
    M=exp_upper(t*b*b/(1-2*t/m) if zero else F(0))*root(1/F(__import__('functools').reduce(lambda x,y:x*y,den,F(1))),2)
    S=root(max(1/d for d in den),2);D=root(sum((1/d-1)**2 for d in den),2)
    mu=2*t*b/(m-2*t)*root(m,2) if zero else F(0)
    return M,S,D,mu

def scan(zero):
    tt=[.25,.5,.75,1,1.2,1.3,1.4] if zero else [1,1.5,2,2.5,3,3.5,4,4.5,5,5.25,5.5,5.75]
    pars=[]
    for x in tt:
        t=F(str(x));M,S,D,mu=tilted(t,zero)
        pars.append((t,M,affine_norm(P,8,S,D,mu),affine_norm(FF,8,S,D,mu),affine_norm(FF,6,S,D,mu),affine_norm(FF,2,S,D,mu),affine_norm(R,4,S,D,mu)))
    rows=[]
    for R0 in ([3,4,5,6,7,8,9,10,11,12]if zero else[2.5,3.,3.5,4.,4.5,5.,5.5,6.]):
        R0=F(str(R0));w=F(1,2);opts=[]
        for t0,M,pp,fp,f6,f2,rp in pars:
            E=min(F(1),M/exp_lower(t0*R0*R0))
            E4=root(E,4);E316=root(E**3,16);E2=root(E,2)
            Rt=root(Z,4)*rp*E4
            logtailF=4*root(Z**5,16)*(1+f6)*E316+(1+f2)*E2
            logtail=4*root(Z**5,16)*E316+E2
            Bt=2/w*(logtailF+root(Z,4)*pp*(1+fp)*E4)
            Ct=2/w*(logtail+root(Z,4)*pp*E4)
            A=(Rt+Bt+root((Rt+Bt)**2+4*Rt*Ct,2))/2;err=A+Rt/2
            opts.append((err,t0,E,Rt,Bt))
        err,t0,E,Rt,Bt=min(opts)
        rows.append(dict(cut_start=float(R0),cut_end=float(R0+w),t=float(t0),gamma_tail=float(E),err=float(err),err_exact=str(err)))
    return rows

def model_cut():
    # full model b*=B-2U+2chi, baseline linear -QX. D=B+QX.
    # actual L4 D bound based on exact Gaussian chaos from physical MLMC checkpoint.
    J=json.loads(Path('/tmp/tirg-scale-preflight-20261227/unbiased_mlmc/defect_moment_bound.json').read_text())
    D=[F(x)for x in J['gaussian_l2']['D']]
    D4=root(Z,8)*hpoly(D,8)
    U4=F('1.154897627706494466885243');chi4=F('.181262862486227796043840')
    corr4=D4+2*U4+2*chi4
    t=F('5.75');a=[F(1,40)if k==0 else F(1)for k in K]
    den=[1-2*t*ai/qi for ai,qi in zip(a,q)]
    M=exp_upper(t*b*b/40/(1-t/(20*m)))*root(1/F(__import__('functools').reduce(lambda x,y:x*y,den,F(1))),2)
    rows=[]
    e=F('.006555103724023863318')/2
    for R0 in [3.5,4,4.5,5,5.5,6]:
        E=min(F(1),M/exp_lower(t*F(str(R0))**2));tail=corr4*root(Z,8)*root(E,8)/2
        fee=F('.016')*(e+tail)**2
        rows.append(dict(cut_start=R0,model_diff_L2_half=float(tail),model_entropy_fee=float(fee),fee_exact=str(fee)))
    return dict(D_L4=float(D4),model_correction_L4=float(corr4),rows=rows)
out=dict(scope="strict analytic rectangle score-tail and compact modeled reverse extension pricing; no camera KL gain claimed",zero=scan(True),nonzero=scan(False),model_cut=model_cut())
(here/'rectangle_tail.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
