"""Fixed observed camera stationary weak signed witness via pathwise conditional deformation.
Original model zero source, hidden-coordinate gauge only. Numerical pilot, not a certified coefficient."""
from fixed_witness_tangent_residual import *
from passive_second_mehler import SecondLead
from passive_mehler_potential import Potential,calc_b
def static_scores(X):
    H=Potential(3.5);S=SecondLead(3.5,41.2)
    b,B,DB,Bz,F=calc_b(X);h0,dh0=H.h0(X);h1,dh1=H.h1(X);hc=h0+h1+41.2*Bz
    ell,grad,_=S.eval(X,S.C(X));_,_,odd,even=features(X)
    fit0=json.loads((here/'passive_second_residual_fit.json').read_text())['rows'][0]['coeff']
    e2,_,_=apply(even,np.array(fit0));ell=ell+e2
    # k=log-density quadratic term + h²/2; f2 is conservative second order drift potential.
    k=ell-(41.2**2)*np.sum(abs(X)**2,axis=1)/4+hc*hc/2
    return hc,k,ell
class Shifted:
    def __init__(self,chain,g):
        self.chain=chain;self.g=np.array(g,float);self.c=41.2;self.steps=0
    def defect(self,X,g):
        Y=X.copy();Y[:,i0]+=g*self.c;F,KF=M.field(np.stack([Y,K*Y]))
        out=(mref-1)*X-M.modes(F**3)/6+g[:,None]*(M.modes(F*KF)-.5*K*M.modes(F*F));out[:,i0]-=g*self.c
        return out
    def step(self,X,inc):
        C=self.chain;base=C.a*X+C.beta*self.defect(X,self.g)+inc;Y=base.copy();pending=np.arange(len(X))
        for _ in range(80):
            if not len(pending):break
            z=base[pending]+C.beta*self.defect(Y[pending],self.g[pending])
            err=np.linalg.norm(z-Y[pending],axis=1);new=err<1e-12;Y[pending[~new]]=z[~new];pending=pending[~new]
        assert not len(pending),'row-local passive deformation solve failed'
        return Y
def run(seed=202612270631,n=128,h=.001,g=.002,paired=True):
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);F=RefChain(h/2);W=Duhamel(C);U,CG,P=build(W);ur=raw_poly(U);pr=raw_poly(P)
    X,p=sample(rng,n);hbar,kbar,ell=static_scores(X);# subtract fixed empirical constant only for variance; conditional exact mean zero in continuum.
    kbar-=kbar.mean()
    uv,_=W.polygrad(X,'u');u1,_=eval_raw(X,ur);_,pg=W.polygrad(X);cp0=dot(Cvec(X),pg);_,cp1=eval_raw(X,pr,Cvec(X))
    # numerical deformation all arms share exact initial shifted Y=x and Gaussian Brownian
    levels=2 if paired else 1;steps=round(.016/h);sub=round(.004/h);OUT=[]
    gs=np.array([0.,g,-g,g/2,-g/2]);narm=len(gs)
    for row,x in enumerate(np.array_split(X,(n+15)//16)):
        m=len(x);xs=np.tile(x,(narm,1));gvec=np.repeat(gs,m);A=[Shifted(ch,gvec)for ch in [C,F][:levels]]
        Y=[xs.copy()for _ in range(levels)];U0=[x.copy()for _ in range(levels)];Z0=[np.zeros_like(x)for _ in range(levels)];D0=[Cvec(x)for _ in range(levels)]
        films=[[xs.copy()]for _ in range(levels)];uf=[[x.copy()]for _ in range(levels)];zf=[[np.zeros_like(x)]for _ in range(levels)]
        def step(j,ch,z):
            inc=ch.c*z;Y[j]=A[j].step(Y[j],np.tile(inc,(narm,1)));U0[j]=ch.a*U0[j]+inc;v=Cvec(U0[j]);Z0[j]=ch.a*Z0[j]+ch.beta*(D0[j]+v);D0[j]=v
        for k in range(steps):
            z1=realnoise(rng,m,N)
            if paired:
                z2=realnoise(rng,m,N);z=(F.a*F.c*z1+F.c*z2)/C.c;step(0,C,z);step(1,F,z1);step(1,F,z2)
            else:step(0,C,z1)
            if (k+1)%sub==0:
                for j in range(levels):films[j].append(Y[j].copy());uf[j].append(U0[j].copy());zf[j].append(Z0[j].copy())
        R=[]
        for l in range(levels):
            ph=W.phi(np.array(films[l])).reshape(narm,m);oo=W.phi(np.array(uf[l]));tt=dphi(W,np.array(uf[l]),np.array(zf[l]))
            v1=(ph[1]-ph[2])/(2*g);v2=(ph[1]+ph[2]-2*ph[0])/(2*g*g)
            f1=(ph[3]-ph[4])/g;f2=(ph[3]+ph[4]-2*ph[0])/(g*g/2)
            # Richardson finite-g approximation of conditional derivatives
            r1=(4*f1-v1)/3;r2=(4*f2-v2)/3
            R.append(np.c_[ph[0],ph[0]-oo-tt,r1,r2,f1-v1,f2-v2])
        OUT.append(np.stack(R))
        print('batch',row+1,time.time()-t,flush=True)
    A=np.concatenate(OUT,axis=1);results=[]
    for l in range(levels):
        phi=A[l,:,0];res=A[l,:,1];v1=A[l,:,2];v2=A[l,:,3]
        # Conditional expectation of phi: OU exact uγ + first Duhamel u1 + numerical second-order path residual.
        cond=uv+u1+res
        parts=np.c_[kbar*cond,hbar*v1,v2];S=2*parts.sum(1)
        raw=2*(kbar*phi+hbar*v1+v2)
        names=['k_u','h_first','second','combined_signed','combined_raw']
        values=np.c_[parts,S,raw]
        results.append(dict(level=l,terms=[dict(name=name,mean=float(v.mean()),SE=float(sd(v)/np.sqrt(n)),RMS=float(np.mean(v*v)**.5))for name,v in zip(names,values.T)],richardson_d1_RMS=float(np.mean(A[l,:,4]**2)**.5),richardson_d2_RMS=float(np.mean(A[l,:,5]**2)**.5)))
    if paired:
        cond=uv[None,:]+u1[None,:]+A[:,:,1];SS=2*(kbar[None,:]*cond+hbar[None,:]*A[:,:,2]+A[:,:,3]);d=SS[1]-SS[0];pair=dict(mean=float(d.mean()),SE=float(sd(d)/np.sqrt(n)),RMS=float(np.mean(d*d)**.5))
    else:pair=None
    result=dict(scope='original zero-external-source conditional shifted-coordinate deformation, fixed observed Wick witness; approximate stationary response h/ell, paired numerical paths and finite-difference derivatives; no true coefficient/finite-g inference',seed=seed,n=n,proposals=p,c=41.2,h=[h,h/2]if paired else[h],g_test=[g,g/2],results=results,paired_signed_delta=pair,elapsed=time.time()-t)
    tag='paired'if paired else'single';(here/f'fixed_witness_stationary_response_{tag}.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_stationary_response_{seed}.npz',rows=A,hbar=hbar,kbar=kbar,ell=ell,uv=uv,u1=u1);print(result,flush=True)
if __name__=='__main__':run()
