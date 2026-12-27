"""Known passive Gibbs with full independently calibrated H, infinitesimal activity only.
No physical trajectories or acquired frames. Shifted Gaussian importance/gauge, independent QMC."""
from passive_flux_curl_coefficient import *
from scipy.optimize import root
from scipy.stats import qmc
from scipy.special import ndtri
import copy, sys

def shift(M,H):
    r=float(M.rs[0]); u=M.u
    def fun(z):
        a=np.exp(z[0]); mu=z[1]; v=np.sum(1/(M.K+a))
        return [a-r-u*(mu*mu+v)/2,r*mu+u*mu**3/6+u*mu*v/2-H]
    o=root(fun,[np.log(5.),-1.]); assert o.success and np.max(abs(np.array(fun(o.x))))<1e-8
    return float(np.exp(o.x[0])),float(o.x[1])

def proposal_shift(M,H,m,mu,power,seed):
    v=qmc.Sobol(M.N,scramble=True,seed=seed).random_base2(power)
    r=ndtri(np.clip(v,1e-15,1-1e-15)); z=np.empty_like(r,complex);n=M.i0
    z[:,n]=r[:,n];z[:,n+1:]=(r[:,n+1:]+1j*r[:,n-1::-1])/np.sqrt(2);z[:,:n]=z[:,n+1:][:,::-1].conj()
    Y=z/np.sqrt(M.K+m);X=Y.copy();X[:,n]+=mu;lw=[]
    for i in range(0,len(X),16):
        xx=X[i:i+16];F=M.field(xx)
        lw.append(.5*(m-float(M.rs[0]))*np.sum(abs(xx)**2,axis=1)-M.u*np.mean(F**4,axis=(-3,-2,-1))/24+(H-m*mu)*xx[:,n].real)
    return X,Y,np.concatenate(lw)

def training(M,G,H,X,Y,w,pre):
    pp=[];dd=[]
    for k in range(0,len(X),8):
        x=X[k:k+8];y=Y[k:k+8];P,_=decompose(M,x,drift(M,x));P[:,M.i0]+=H
        rows=[primal_eval(G,y,P,cam)for cam in CAM];F=np.stack([q[0]for q in rows],1);Q=np.stack([q[1]for q in rows],1)
        pq=np.concatenate([F[...,None,:],Q],3);pp.append(np.einsum('ncpki,ncpli->ncpkl',pq,pq))
        F,Q=dual_eval(G,y,P,pre);dq=np.concatenate([F[:,None],Q],1);dd.append((dq@dq.conj().transpose(0,2,1)).real)
    p=np.einsum('n,ncpij->cpij',w,np.concatenate(pp));d=np.einsum('n,nij->ij',w,np.concatenate(dd))
    return np.stack([[fit(h)for h in row]for row in p]),fit(d)

def go(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1]
    m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m
    pre=dual_setup(G);check_dual(G,pre)
    panels=[]
    for seed in ROOTS:
        X,Y,lw=proposal_shift(M,H0,m,mu,11,seed);w=np.exp(lw[:512]-logsumexp(lw[:512]))
        print(R,seed,'ESS training',1/(w@w),flush=True)
        panels.append((X,Y,lw,training(M,G,H0,X[:512],Y[:512],w,pre)))
    allrows=[]
    for held,(X,Y,lw,_) in enumerate(panels):
        p,d=panels[1-held][3];rows=[]
        for i in range(0,len(X),8):
            x=X[i:i+8];y=Y[i:i+8];P,_=decompose(M,x,drift(M,x));P[:,M.i0]+=H0
            rows.append(eval_trial(G,y,P,pre,p,d))
        vals=[np.concatenate([q[k]for q in rows])for k in range(4)];lev=[]
        for count in (512,1024,2048):
            w=np.exp(lw[:count]-logsumexp(lw[:count]));v,pn,dn,old=vals
            coef=np.einsum('n,ncp->cp',w,v[:count]);p0=np.sqrt(np.einsum('n,ncp->cp',w,pn[:count]));d0=np.sqrt(w@dn[:count]);err=p0*d0
            lev.append(dict(nodes=count,ESS=float(1/(w@w)),coeff=coef.tolist(),raw_coeff=np.einsum('n,ncp->cp',w,old[:count]).tolist(),err=err.tolist(),primal=p0.tolist(),dual=float(d0),nominal_separate=(abs(coef)>err).tolist()))
        print(R,held,'m,mu',m,mu,'ESS',lev[-1]['ESS'],'A/B',lev[-1]['coeff'],'err',lev[-1]['err'],flush=True)
        allrows.append(dict(held=held,prim_beta=p.tolist(),dual_beta=d.tolist(),levels=lev))
    (HERE/f'R{R}_passive_finite_field_flux.json').write_text(json.dumps(dict(R=R,H=H0,reference_mass=m,reference_mean=mu,scope='full calibrated constant H passive reference; first-order g only, QMC moments nominal, no physical samples',roots=allrows),indent=2)+'\n')
if __name__=='__main__':
    for R in ([int(sys.argv[1])]if len(sys.argv)>1 else PARAM):go(R)
