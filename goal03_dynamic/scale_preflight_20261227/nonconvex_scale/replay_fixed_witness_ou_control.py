"""Replay independent OU path tangent on same innovations of physical conditional pilot.
Analytic reference conditional terms, no extra physical trajectories, diagnostic variance."""
from fixed_witness_ou_second_operator import *
from fixed_witness_stationary_response import static_scores
from fixed_witness_tangent_residual import dphi
from pathlib import Path
def bc(X):
    F,KF=M.field(np.stack([X,K*X]));v=M.modes(F*KF)-.5*K*M.modes(F*F)-c*.5*M.modes(F*F);v[:,i0]-=c;return v
def dbc(X,v):
    F,KF,V,KV=M.field(np.stack([X,K*X,v,K*v]));return M.modes(V*KF+F*KV)-K*M.modes(F*V)-c*M.modes(F*V)
def second_phi(W,film,V,Z):
    out=np.zeros(film.shape[1])
    for ix,pairs,patterns in W.noise_terms:
        for t,wgt,fc,const in patterns:
            X=[film[t[i],:,ix[i]]for i in range(4)];v=[V[t[i],:,ix[i]]for i in range(4)];z=[Z[t[i],:,ix[i]]for i in range(4)]
            a=sum(z[i]*np.prod([X[j]for j in range(4)if j!=i],axis=0)for i in range(4))
            a+=sum(v[i]*v[j]*np.prod([X[k]for k in range(4)if k not in (i,j)],axis=0)for i,j in combinations(range(4),2))
            for coeff,(i,j,k,l) in zip(fc,pairs):a-=coeff*(z[k]*X[l]+z[l]*X[k]+v[k]*v[l])
            out+=wgt*a.real
    return out
def load_poly(j):
    d=np.load(here/'fixed_witness_ou_second_polynomials.npz')
    return {tuple(int(x)for x in k if x!=-1):float(v)for k,v in zip(d[f'keys{j}'],d[f'coef{j}'])}
def run(seed=202612270631,n=128,h=.001):
    import time
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);F=RefChain(h/2);W=Duhamel(C);X,p=sample(rng,n)
    physical=np.load(here/f'fixed_witness_stationary_response_{seed}.npz');P=physical['rows'];hc=physical['hbar'];kc=physical['kbar'];uv=physical['uv'];u1=physical['u1']
    # reconstruct observed reference conditional expectations exactly as polynomial.
    ref1,_=eval_raw(X,load_poly(1));ref2,_=eval_raw(X,load_poly(2))
    res=[];steps=round(.016/h);sub=round(.004/h)
    for x in np.array_split(X,(n+15)//16):
        m=len(x);Y=[x.copy(),x.copy()];V=[np.zeros_like(x),np.zeros_like(x)];Z=[np.zeros_like(x),np.zeros_like(x)]
        films=[[x.copy()],[x.copy()]];vf=[[np.zeros_like(x)],[np.zeros_like(x)]];zf=[[np.zeros_like(x)],[np.zeros_like(x)]]
        def step(j,ch,z):
            old=Y[j];v=V[j];new=ch.a*old+ch.c*z;vn=ch.a*v+ch.beta*(bc(old)+bc(new))
            zn=ch.a*Z[j]+ch.beta*(dbc(old,v)+dbc(new,vn)-.5*c*c*(old+new))
            Y[j]=new;V[j]=vn;Z[j]=zn
        for k in range(steps):
            z1=realnoise(rng,m,N);z2=realnoise(rng,m,N);z=(F.a*F.c*z1+F.c*z2)/C.c
            step(0,C,z);step(1,F,z1);step(1,F,z2)
            if (k+1)%sub==0:
                for j in range(2):films[j].append(Y[j].copy());vf[j].append(V[j].copy());zf[j].append(Z[j].copy())
        rows=[]
        for l in range(2):
            pf=np.array(films[l]);vv=np.array(vf[l]);zz=np.array(zf[l]);d1=dphi(W,pf,vv);d2=second_phi(W,pf,vv,zz)
            # independent second directional check and first derivative check on initial pilot group
            if not res:
                g=.0005
                ap=W.phi(pf+g*vv+g*g*zz);am=W.phi(pf-g*vv+g*g*zz);a0=W.phi(pf)
                assert np.max(abs(d1-(ap-am)/(2*g)))<1e-6
                assert np.max(abs(d2-(ap+am-2*a0)/(2*g*g)))<1e-5
            rows.append(np.c_[d1,d2])
        res.append(np.stack(rows))
    U=np.concatenate(res,axis=1)
    # The empirical centering of kbar is corrected by n/(n−1) (U-statistic covariance).
    rows=[];S=[]
    for l in range(2):
        cond=uv+u1+P[l,:,1]
        a=kc*cond*n/(n-1);b=hc*P[l,:,2];d=P[l,:,3]
        bcv=hc*(P[l,:,2]-U[l,:,0]+ref1);dcv=P[l,:,3]-U[l,:,1]+ref2
        raw=2*(a+b+d);ctrl=2*(a+bcv+dcv);stat=kc*(uv+u1)*n/(n-1)+hc*ref1+ref2
        dyn=kc*P[l,:,1]*n/(n-1)+hc*(P[l,:,2]-U[l,:,0])+P[l,:,3]-U[l,:,1]
        assert np.max(abs(ctrl-2*(stat+dyn)))<1e-12
        vals=np.c_[a,b,d,bcv,dcv,raw,ctrl,2*stat,2*dyn]
        names=['k_u','h_first','second','h_first_cv','second_cv','dual_base','dual_control','static_control','dynamic_correction']
        rows.append(dict(level=l,terms=[dict(name=name,mean=float(v.mean()),SE=float(sd(v)/np.sqrt(n)),RMS=float(np.mean(v*v)**.5))for name,v in zip(names,vals.T)],OU_first_residual_mean=float(np.mean(U[l,:,0]-ref1)),OU_second_residual_mean=float(np.mean(U[l,:,1]-ref2)),OU_second_residual_SE=float(sd(U[l,:,1]-ref2)/np.sqrt(n))))
        S.append(ctrl)
    d=S[1]-S[0];out=dict(scope='exact auxiliary OU conditional polynomial and same-innovation numerical tangent replay, physical h/ell approximations remain, no strict coefficient',seed=seed,n=n,proposals=p,rows=rows,paired_control_delta=float(np.mean(d)),paired_control_delta_SE=float(sd(d)/np.sqrt(n)),elapsed=time.time()-t)
    (here/'replay_fixed_witness_ou_control.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/'replay_fixed_witness_ou_control.npz',OU=U,ref1=ref1,ref2=ref2);print(out,flush=True)
if __name__=='__main__':run()
