"""Canonical fixed witness physical PASSIVE analytic weak tangent correction.
No finite active-drive paths; coupled OU polynomial controls, no continuum/statistical certificate."""
from physical_quartic_batch_tangent import *
from fixed_witness_canonical import CanonicalDuhamel,RefChain
from fixed_witness_tangent_residual import dphi
def phi2(W,X,V,Z):
    out=np.zeros(X.shape[1])
    for ix,pairs,patterns in W.noise_terms:
        for t,wgt,fc,const in patterns:
            x=[X[t[i],:,ix[i]]for i in range(4)];v=[V[t[i],:,ix[i]]for i in range(4)];z=[Z[t[i],:,ix[i]]for i in range(4)]
            a=sum(z[i]*np.prod([x[j]for j in range(4)if j!=i],axis=0)for i in range(4))
            for i,j in combinations(range(4),2):a+=v[i]*v[j]*np.prod([x[k]for k in range(4)if k not in [i,j]],axis=0)
            for cv,(_,_,k,l)in zip(fc,pairs):a-=cv*(z[k]*x[l]+x[k]*z[l]+v[k]*v[l])
            out+=wgt*a.real
    return out
def run30(seed=202612270666,n=128,h=.001):
    t=time.time();rng=np.random.default_rng(seed);W=CanonicalDuhamel(RefChain(.001));X,pr=sample(rng,n);FST=Fast();hs,ells=FST.eval(X);offset=json.loads((here/'fixed_witness_static_stein.json').read_text())['independent_center_offset'];ks=ells-.25*c*c*np.sum(abs(X)**2,axis=1)+hs*hs/2-offset
    C=[Chain(h),Chain(h/2)];OUT=[]
    for row,inds in enumerate(np.array_split(np.arange(n),(n+15)//16)):
       x=X[inds];nn=len(x);y=np.r_[x,x];Z=np.zeros_like(y)
       P=[y.copy(),y.copy()];V=[Z.copy(),Z.copy()];Q=[Z.copy(),Z.copy()]
       Y=[y.copy(),y.copy()];U=[Z.copy(),Z.copy()];S=[Z.copy(),Z.copy()];T=[Z.copy(),Z.copy()]
       film=[[[P[j].copy()],[V[j].copy()],[Q[j].copy()],[Y[j].copy()],[U[j].copy()],[S[j].copy()],[T[j].copy()]]for j in range(2)]
       def step(j,z):
           ch=C[j];P[j],V[j],Q[j]=ch.step(P[j],V[j],Q[j],z)
           Y0=Y[j];Y1=ch.a*Y0+ch.sig*z;F0,K0=M.field(np.stack([Y0,K*Y0]));F1,K1=M.field(np.stack([Y1,K*Y1]))
           U1=ch.a*U[j]+ch.beta*(bc(Y0,F0,K0)+bc(Y1,F1,K1))
           S[j]=ch.a*S[j]+ch.beta*(dB(F0,K0,U[j])+dB(F1,K1,U1)-.5*c*c*(Y0+Y1))
           T[j]=ch.a*T[j]+ch.beta*(D(Y0,F0)+D(Y1,F1));Y[j]=Y1;U[j]=U1
       for k in range(round(.016/h)):
           z1=realnoise(rng,nn,N);z2=realnoise(rng,nn,N);z1=np.r_[z1,-z1];z2=np.r_[z2,-z2];zc=(C[1].a*C[1].sig*z1+C[1].sig*z2)/C[0].sig
           step(0,zc);step(1,z1);step(1,z2)
           if (k+1)%round(.004/h)==0:
              for j in range(2):
                 for i,A in enumerate([P[j],V[j],Q[j],Y[j],U[j],S[j],T[j]]):film[j][i].append(A.copy())
       out=[]
       for j in range(2):
           p,v,w,y,u,s,z=map(np.array,film[j]);physical=W.phi(p);ou=W.phi(y);dr=dphi(W,y,z)
           dp=dphi(W,p,v)-dphi(W,y,u);d2=phi2(W,p,v,w)-phi2(W,y,u,s)
           rows=np.stack([physical-ou-dr,dp,d2],axis=-1).reshape(2,nn,3).mean(0)
           parts=2*rows*np.c_[ks[inds],hs[inds],np.ones(nn)];out.append(np.c_[rows,parts,parts.sum(1)])
       OUT.append(np.stack(out));np.savez_compressed(here/f'fixed_witness_canonical_tangent_{seed}.npz',rows=np.concatenate(OUT,axis=1))
       print('batch',row+1,'elapsed',time.time()-t,flush=True)
    R=np.concatenate(OUT,axis=1);rows=[]
    for j in range(2):
       for k,a in enumerate(R[j].T):rows.append(dict(level=j,index=k,mean=float(a.mean()),SE=float(a.std(ddof=1)/np.sqrt(n)),RMS=float(np.sqrt(np.mean(a*a)))))
    dd=R[1,:,6]-R[0,:,6];out=dict(scope='canonical fixed witness analytic discrete passive weak tangents physical-minus-OU controls; no finite active movies or continuum/actual sign certificate',seed=seed,n=n,proposals=pr,h=[h,h/2],rows=rows,paired_grid_mean=float(dd.mean()),paired_grid_SE=float(dd.std(ddof=1)/np.sqrt(n)),elapsed=time.time()-t)
    (here/'fixed_witness_canonical_tangent.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run30(n=int(os.environ.get('TIRG_N',128)))
