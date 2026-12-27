"""R4 negative-r passive static response near matched anchor, no time arrow.
Use exact response decomposition b=(b-c e0)+c e0 after equilibrium initialization.
"""
from R3_passive_response_tangent import *
from passive_nonconvex_gap import certificate
from passive_gibbs_rejection import weight
R=4;r=-.170406427386246;m=1.2;center=250.7931519592101
class Centered(PassiveAnchor):
    def step_static_tangent(self,X,V,z,tol=1e-12):
        U=V.copy();U[0]+=self.h/2*self.b0(X)
        F=self.model.field(X);Y=self.solve(self.a*X+self.beta*self.D(X)+self.c*z,tol=tol)
        rhs=self.a*U+self.beta*self.dd(F,U)
        rhs[0,:,self.model.i0]-=2*self.beta[self.model.i0]*center
        rhs[1,:,self.model.i0]+=2*self.beta[self.model.i0]
        T=self.solve_tan(Y,rhs);T[0]+=self.h/2*self.b0(Y)
        return Y,T
def tail():
    G=F('0.30782442');c=F(str(center));M=FieldModel(R,[(r,0)],1);K=M.K;V=[1/(F(int(k))+F('1.2'))for k in K];mu=sum(F(int(k))*v for k,v in zip(K,V));raw=certificate(4,str(r),'1.2',21,'.58')
    assert G<F(raw['spectral_gap_lower'])
    raw2=F(raw['b_L2_upper'])**2/21
    centered2=raw2-mu*mu+(mu-c)**2;B=up_sqrt(21*centered2)
    # Average over exact frozen sample times [24,30], spacing .016, last <=30.
    # Upper tail for each time uses lower exponential series then sums.
    times=[F(24)+F('0.016')*i for i in range(376)]
    Q=10**24
    D=sum(F(int(Q/(G*lower_exp(G*t)))+1,Q)for t in times)/len(times)
    out=dict(scope='rigorous ideal continuous stationary centered-source average-horizon tails, original negative-r passive gap',center=str(c),gaussian_Bmean=str(mu),gap_lower=str(G),b_centered_L2_upper=str(B),b_centered_L2_display=float(B),n_times=len(times),
             g_tail_upper=str(B*D),H_tail_upper=str(D),g_tail_display=float(B*D),H_tail_display=float(D))
    return out
def initial(C,seed,n):
    rng=np.random.default_rng(seed);M=C.model;a=[];p=0
    while sum(map(len,a))<n and p<4096:
        X=realnoise(rng,32,C.N)/np.sqrt(M.K+m);a.append(X[np.log(rng.random(32))<weight(M,X,r,m)]);p+=32
    X=np.concatenate(a)[:n];assert len(X)==n
    return X,p
def worker(cfg):
    h=cfg['h'];n=cfg['n'];seed=cfg['seed'];C=Centered(R,r,h);D=Centered(R,r,h/2)
    X,prop=initial(C,cfg['initial_seed'],n);X0=X.copy();Y=X.copy();V=np.zeros((2,*X.shape),complex);W=V.copy();rng=np.random.default_rng(seed);st=time.time()
    B=round(cfg['burn']/h);T=round(cfg['total']/h);stride=round(.016/h);samples=[]
    for j in range(T):
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(D.a*D.c*z1+D.c*z2)/C.c
        X,V=C.step_static_tangent(X,V,zc)
        Y,W=D.step_static_tangent(Y,W,z1);Y,W=D.step_static_tangent(Y,W,z2)
        if j+1>=B and (j+1-B)%stride==0:samples.append(np.stack([V[:,:,C.model.i0].real,W[:,:,D.model.i0].real]))
        if j%1000==999:print('R4 centered static response',seed,j+1,T,time.time()-st,flush=True)
    a=np.array(samples);assert len(a)==376;p=here/f'R4_passive_centered_response_{seed}'
    p.with_suffix('.json').write_text(json.dumps(dict(cfg=cfg,initial_proposals=prop,elapsed=time.time()-st,shape=list(a.shape),solver_residual=[C.tan_res,D.tan_res]),indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),samples=a,initial=X0)
    return str(p.with_suffix('.npz'))
def run(manifest,workers):
    M=json.loads(Path(manifest).read_text());assert M['R']==4 and M['r']==r and M['m']==m and M['center']==center;t=time.time()
    paths=[here/f'R4_passive_centered_response_{c["seed"]}.npz'for c in M['blocks']];assert all(not q.exists()for q in paths)
    with Pool(workers)as p:p.map(worker,M['blocks'])
    a=np.concatenate([np.load(q)['samples']for q in paths],axis=3).mean(0);n=a.shape[-1];d=a[1]-a[0];pm=a.mean(-1);se=a.std(-1,ddof=1)/np.sqrt(n);dse=d.std(-1,ddof=1)/np.sqrt(n);P=tail();q=float(student.ppf(.975,n-1));rad=q*se[1]+abs(d.mean(-1))+q*dse+np.array([P['g_tail_display'],P['H_tail_display']])
    out=dict(scope='paired finite-step centered-source static response diagnostic; rigorous analytical horizon tail only',manifest=M,n=n,channels=['g_centered','H_eff'],rows=pm.tolist(),SE=se.tolist(),paired_delta=d.mean(-1).tolist(),paired_SE=dse.tolist(),expanded_nominal=[(pm[1]-rad).tolist(),(pm[1]+rad).tolist()],tail=P,
        Hprime_eff_using_tangent=float(-center-pm[1,0]/pm[1,1]),Hprime_eff_using_iid_Var=float(-center-pm[1,0]/.3622909428265131),Hprime_phys_using_iid_Var=float((-center-pm[1,0]/.3622909428265131)/(4/3)**3),elapsed=time.time()-t)
    p=here/'R4_passive_centered_response_result';p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),chain_means=a);print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--manifest');p.add_argument('--workers',type=int,default=2);p.add_argument('--tail-audit',action='store_true');a=p.parse_args()
    if a.tail_audit:
        out=tail();(here/'R4_centered_response_tail.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k.endswith('_display')})
    else:run(a.manifest,a.workers)
