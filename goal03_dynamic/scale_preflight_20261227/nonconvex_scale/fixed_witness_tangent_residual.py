"""Physical passive dual residual with paired OU first response control.
Numerical paired .001/.0005 movie, detector exactly integrated, two independent antithetic replicas.
No certified continuum, probability, or weak KL."""
from fixed_witness_wick_resolvent import *
def Cvec(X):return (mref-1)*X-M.modes(M.field(X)**3)/6
def dphi(W,film,Z):
    out=np.zeros(film.shape[1])
    for ix,pairs,patterns in W.noise_terms:
        for t,wgt,fc,const in patterns:
            v=[film[t[i],:,ix[i]]for i in range(4)];z=[Z[t[i],:,ix[i]]for i in range(4)]
            a=sum(z[i]*np.prod([v[j]for j in range(4)if j!=i],axis=0)for i in range(4))
            for coef,(i,j,k,l)in zip(fc,pairs):a-=coef*(z[k]*v[l]+v[k]*z[l])
            out+=wgt*a.real
    return out
def run(seed=202612270629,n=192,h=.001):
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);F=RefChain(h/2);W=Duhamel(C);X,proposal_count=sample(rng,n);U,CG,P=build(W);ur=raw_poly(U);pr=raw_poly(P)
    cvec=Cvec(X);u1,_=eval_raw(X,ur);_,cp1=eval_raw(X,pr,cvec);_,pg=W.polygrad(X);cp0=dot(cvec,pg);const=float(U.get((),0.)+CG.get((),0.));out=[];steps=round(.016/h);sub=round(.004/h);rep=2
    for row,x in enumerate(np.array_split(X,(n+15)//16)):
        x4=np.tile(x,(2*rep,1));Ys=[x4.copy(),x4.copy()];Us=[x4.copy(),x4.copy()];Zs=[np.zeros_like(x4),np.zeros_like(x4)];Cs=[Cvec(x4),Cvec(x4)]
        pfilm=[[v.copy()]for v in Ys];ufilm=[[v.copy()]for v in Us];zfilm=[[v.copy()]for v in Zs]
        def step(j,chain,noise):
            inc=chain.c*noise;Ys[j]=chain.solve(chain.mean_passive(Ys[j])+inc,tol=1e-12);Us[j]=chain.a*Us[j]+inc;cn=Cvec(Us[j]);Zs[j]=chain.a*Zs[j]+chain.beta*(Cs[j]+cn);Cs[j]=cn
        for k in range(steps):
            z1=realnoise(rng,len(x)*rep,N);z2=realnoise(rng,len(x)*rep,N);z1=np.r_[z1,-z1];z2=np.r_[z2,-z2];z=(F.a*F.c*z1+F.c*z2)/C.c
            step(0,C,z);step(1,F,z1);step(1,F,z2)
            if (k+1)%sub==0:
                for j in range(2):pfilm[j].append(Ys[j].copy());ufilm[j].append(Us[j].copy());zfilm[j].append(Zs[j].copy())
        rs=[]
        for j in range(2):
            pf=np.array(pfilm[j]);uf=np.array(ufilm[j]);zf=np.array(zfilm[j]);pval=W.phi(pf);uval=W.phi(uf);tval=dphi(W,uf,zf)
            # deterministic directional audit at first batch
            if row==0:
                eps=1e-5;fd=(W.phi(uf+eps*zf)-W.phi(uf-eps*zf))/(2*eps);assert np.max(abs(fd-tval))<1e-11
            dif=(pval-uval).reshape(2,rep,len(x)).mean(0).T;tang=tval.reshape(2,rep,len(x)).mean(0).T
            rs.append(np.stack([dif,tang],axis=-1))
        out.append(np.stack(rs))
        if row%3==2:print('batch',row+1,time.time()-t,flush=True)
    R=np.concatenate(out,axis=1);rows=[]
    for l in range(2):
        dif=R[l,:,:,0];tang=R[l,:,:,1]
        for label,a in [('psi0',dif+cp0[:,None]),('psi1_analytic',dif-u1[:,None]+cp1[:,None]+const),('psi1_path_tangent',dif-tang+cp1[:,None]+const)]:
            p=a[:,0]*a[:,1];rows.append(dict(level=l,trial=label,cross_mean=float(p.mean()),cross_SE=float(sd(p)/np.sqrt(n)),replica_RMS=float(np.mean(a*a)**.5),mean=float(a.mean())))
        err=tang-u1[:,None];rows.append(dict(level=l,trial='tangent_minus_analytic_u1',cross_mean=float(np.mean(err[:,0]*err[:,1])),cross_SE=float(sd(err[:,0]*err[:,1])/np.sqrt(n)),replica_RMS=float(np.mean(err*err)**.5),mean=float(err.mean())))
    a=R[0,:,:,0]-R[0,:,:,1]+cp1[:,None]+const;b=R[1,:,:,0]-R[1,:,:,1]+cp1[:,None]+const;dd=b[:,0]*b[:,1]-a[:,0]*a[:,1]
    out=dict(scope='true passive numerical paths, OU exact discrete reference and first-order numerical tangent; cross replicas with exact conditional detector, no confidence/continuum certificate',seed=seed,n=n,rep=rep,proposals=proposal_count,h=[h,h/2],rows=rows,paired_tangent_cross_delta=float(dd.mean()),paired_tangent_cross_delta_SE=float(sd(dd)/np.sqrt(n)),elapsed=time.time()-t)
    (here/'fixed_witness_tangent_residual.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_tangent_{seed}.npz',rows=R,u1=u1,cp0=cp0,cp1=cp1);print(out,flush=True)
if __name__=='__main__':run()
