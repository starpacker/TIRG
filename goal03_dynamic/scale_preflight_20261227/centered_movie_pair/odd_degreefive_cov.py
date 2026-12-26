"""Exact conditional A_o (degree 3) × dynamic time-even O (degree 5).
Fourier-sparse Wick rank contractions. Polygonal OU development, not a law.
"""
from odd_cubic_cov import *
from functools import lru_cache
c_b=b+b**3/6
trace_o=2*np.sum(dk[np.arange(N),np.arange(N)])
sum_idx=np.array([[ix.get(tuple(ki+kj),-1)for kj in keys]for ki in keys])
pair=np.where(sum_idx>=0,dk[np.maximum(sum_idx,0),np.arange(N)[:,None]],0)
assert np.max(abs(pair-pair.T))<1e-12
tri_lookup=np.full((N,N),-1,int);tri_lookup[D[:,0],D[:,1]]=np.arange(len(D))
assert np.all(tri_lookup[D[:,0],D[:,1]]>=0)

def t3(tr):
    a,c,d=tr[...,0],tr[...,1],tr[...,2]
    return ((q[a]-c1)*pair[c,d]+(q[c]-c1)*pair[a,d]+(q[d]-c1)*pair[a,c])/6-c_b/12
def t5(t):
    s=0
    for i,j in itertools.combinations(range(5),2):s=s+pair[t[...,i],t[...,j]]
    return s/120
t1base=-.5*((q[61]-c1)*c_b+trace_o)
# all triads plus contracted pair; T3 Gaussian mean coefficient.
dk_tri=t3(D)
# exploit vectorization, store exact float64 coefficient table.
def append_pair(trs,p):
    shape=(*trs.shape[:-1],len(p),5)
    out=np.empty(shape,int);out[...,:3]=trs[...,None,:]
    out[...,3]=p;out[...,4]=122-p
    return out
C53=t5(append_pair(D,np.arange(N)))
C53obs=C53[:,obs]
ztri=np.column_stack([np.full(N,61),np.arange(N),122-np.arange(N)])
C31=t3(ztri)
C51=t5(append_pair(ztri,np.arange(N)))
# rank 1: cubic and quintic with all but one indices visible.
L3=D[np.isin(D[:,1],obs)&np.isin(D[:,2],obs)]
L3i=tri_lookup[L3[:,0],L3[:,1]]
L5=[]
for vis in itertools.product(obs,repeat=4):
    k=ix.get(tuple(-np.sum(keys[list(vis)],axis=0)),-1)
    if k>=0:L5.append((k,*vis))
L5=np.array(L5);L5c=t5(L5)
# rank 2: one or three mean indices visible.
Q3=D[np.isin(D[:,2],obs)]
Q3i=tri_lookup[Q3[:,0],Q3[:,1]]
Q5=[]
for vis in itertools.product(obs,repeat=3):
    kv=-np.sum(keys[list(vis)],axis=0)
    for k,kk in enumerate(keys):
        l=ix.get(tuple(kv-kk),-1)
        if l>=0:Q5.append((k,l,*vis))
Q5=np.array(Q5);Q5c=t5(Q5)
print('kernel sizes',len(D),len(L3),len(L5),len(Q3),len(Q5),flush=True)

def coeff(M,v,rank3_const=False):
    B=len(M); tri3=dk_tri+10*(C53@v)
    A=np.zeros((B,N),complex);B2=np.zeros((B,N,N),complex)
    A[:,61]=t1base+3*(C31@v)+15*(v@C51@v)
    k,l,m=L3.T
    x=3*tri3[L3i][None]*M[:,l]*M[:,m]
    for b0 in range(B):np.add.at(A[b0],k,x[b0])
    k,l,m,j,p=L5.T
    x=5*L5c[None]*M[:,l]*M[:,m]*M[:,j]*M[:,p]
    for b0 in range(B):np.add.at(A[b0],k,x[b0])
    k,l,m=Q3.T;x=3*tri3[Q3i][None]*M[:,m]
    for b0 in range(B):np.add.at(B2[b0],(k,l),x[b0])
    k,l,m,j,p=Q5.T;x=10*Q5c[None]*M[:,m]*M[:,j]*M[:,p]
    for b0 in range(B):np.add.at(B2[b0],(k,l),x[b0])
    # Rank 3 constant cancels globally under reversal, with reversal-symmetric local variance.
    T3=10*(M[:,obs]*M[:,122-obs])@C53obs.T
    if rank3_const:T3+=tri3[None]
    return A,B2,T3

@lru_cache(None)
def av(n):
    # ordered raw A polynomial, times/modes; linear entries separately
    ts=[];ks=[];cs=[]
    def add(tr,c,t):
        ks.append(tr);ts.append(np.broadcast_to(t,tr.shape));cs.append(c)
    add(T,.5*coef,[0,0,0]);add(T,-.5*coef,[n,n,n])
    for p in range(n):
        z=p+1
        for u,v,w in [(p,p,1/3),(z,z,1/3),(p,z,1/6),(z,p,1/6)]:
            add(D,.5*w*dc,[u,v,z]);add(D,-.5*w*dc,[u,v,p])
    kk=np.concatenate(ks);tt=np.concatenate(ts);cc=np.concatenate(cs)
    keep=cc!=0;kk=kk[keep];tt=tt[keep];cc=cc[keep]
    ti=tri_lookup[122-kk[:,0],122-kk[:,1]];assert np.all(ti>=0)
    # cache rank1/2 masks using only the six nonzero mean modes; also Wick contraction at opposite momentum.
    masks=[]
    for a in range(3):
        x,y=[j for j in range(3)if j!=a]
        me=np.isin(kk[:,x],obs)&np.isin(kk[:,y],obs)
        cov=kk[:,x]+kk[:,y]==122
        one=np.flatnonzero(me|cov)
        two=np.flatnonzero(np.isin(kk[:,a],obs))
        masks.append((one,two))
    return kk,tt,cc,ti,masks

def contract(M,C,v_cross,A,B,T3):
    # v_cross[k, discrete t] = Cov(Y_{discrete t,k}, Ylocal_-k).
    n=len(M)-1;kk,tt,cc,ti,masks=av(n);out=np.zeros((M.shape[1],3),complex)
    out[:,0]+=.5*np.sum((v_cross[:,0]-v_cross[:,n])[None]*(lin-base)[None]*A[:,::-1],axis=1)
    for a in range(3):
        x,y=[j for j in range(3)if j!=a]
        one,two=masks[a]
        k,l,m=kk[one,a],kk[one,x],kk[one,y];j,p,s=tt[one,a],tt[one,x],tt[one,y]
        f=M[p,:,l].T*M[s,:,m].T+(l+m==122)[None]*C[l,p,s][None]
        out[:,0]+=np.sum(cc[one][None]*v_cross[k,j][None]*A[:,122-k]*f,axis=1)
        k,l,m=kk[two,a],kk[two,x],kk[two,y];j,p,s=tt[two,a],tt[two,x],tt[two,y]
        out[:,1]+=2*np.sum(cc[two][None]*M[j,:,k].T*v_cross[l,p][None]*v_cross[m,s][None]*B[:,122-l,122-m],axis=1)
    prod=np.prod(v_cross[kk,tt],axis=1)
    # aggregate over indexed triads for cheaper batched rank3 contraction
    p3=np.bincount(ti,weights=cc*prod,minlength=len(D))
    out[:,2]+=6*(T3@p3)
    assert np.max(abs(out.imag))<1e-9
    return out.real

def project_dynamic(M,C,dt,fullrank3=False):
    n=len(M)-1;B=M.shape[1]
    nd,wt=np.polynomial.legendre.leggauss(4);nd=(nd+1)/2;wt/=2
    # polynomial product with A of degree3 in all Y, local T degree5 in the interpolation variable, integrand degree5 so 3 nodes enough; use 4 for shared audit.
    result=np.zeros((B,3))
    for p in range(n):
        z=p+1
        for u,w in zip(nd,wt):
            mean=(1-u)*M[p]+u*M[z]
            cross=(1-u)*C[:,:,p]+u*C[:,:,z]
            v=(1-u)*cross[:,p]+u*cross[:,z]
            A,B2,T3=coeff(mean,v,fullrank3)
            result+=w*dt*contract(M,C,cross,A,B2,T3)
    return result

def local_direct(Y):
    de,do=centered_drift(Y)
    return .5*dot(do,q*Y)-.5*dot(de,do)-.5*trace_o*Y[...,61].real

def dynamic(Y,dt):
    X=Y[:-1];W=Y[1:];d=W-X
    nd,wt=np.polynomial.legendre.leggauss(4);nd=(nd+1)/2;wt=wt/2
    r=np.zeros(Y.shape[1])
    for x,w in zip(nd,wt):r+=dt*w*local_direct(X+x*d).sum(0)
    return r

def audit_local():
    # verify raw homogeneous kernel independently against Fourier FFT direct
    rng=np.random.default_rng(202612270515)
    B=1;Y=realnoise(rng,B)/np.sqrt(q)
    # sparse camera+zero+few random modes, enumerate ordered nonzero tuples.
    support=np.array(sorted(set(obs.tolist()+[61,62,60,68,54])))
    Y[:,np.setdiff1d(np.arange(N),support)]=0
    def val(d):
        rr=[]
        for xs in itertools.product(support,repeat=d):
            if not np.any(np.sum(keys[list(xs)],axis=0)):rr.append(xs)
        arr=np.array(rr);cf=t3(arr) if d==3 else t5(arr)
        return (np.prod(Y[:,arr],axis=2)*cf[None]).sum(1)
    p=t1base*Y[:,61]+val(3)+val(5);f=local_direct(Y)
    assert np.max(abs(p-f))<1e-10
    return float(np.max(abs(p-f)))

def audit():
    err=audit_local();rng=np.random.default_rng(202612270516);dt=.002;n=round(.016/dt);_,Pc=camera_operator(dt);C=covariances(dt)
    x=realnoise(rng,1);z=np.array([realnoise(rng,1)for _ in range(n)]);eta=np.array([realnoise(rng,1)[:,obs]for _ in range(5)])
    s,p,e=projection(x,z,eta,'camera',Pc);M=oupath(s,p,dt);start=time.time()
    pr=project_dynamic(M,C,dt);print('rank prediction',pr,'elapsed',time.time()-start,flush=True)
    full=project_dynamic(M,C,dt,True);rev=project_dynamic(M[::-1],C,dt);zero=project_dynamic(np.zeros_like(M),C,dt)
    assert np.max(abs(pr-full))<1e-10 and np.max(abs(pr+rev))<1e-10 and np.max(abs(zero))<1e-10
    vals=[]
    for j in range(32):
        B=16;hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        a,b0,c=projection(hx,hz,he,'camera',Pc);H=oupath(hx-a,hz-b0,dt)
        vs=[]
        for P in (M+H,M+H[::-1],M-H,M-H[::-1]):
            A,_=direct(P);vs.append(A*dynamic(P,dt))
        vals.append(np.mean(vs,axis=0))
    vv=np.concatenate(vals);pred=pr.sum();out=dict(scope='exact conditional cubic×quintic dynamic product on polygon Gaussian development; no physical KL',seed=202612270516,dt=dt,raw_kernel_error=err,predicted_by_rank=pr[0].tolist(),prediction=float(pred),full_rank3_difference=float(np.max(abs(pr-full))),reversal_error=float(np.max(abs(pr+rev))),zero_mean_camera=float(np.max(abs(zero))),MC=float(vv.mean()),MC_SE=float(vv.std(ddof=1)/np.sqrt(len(vv))),z=float((vv.mean()-pred)/(vv.std(ddof=1)/np.sqrt(len(vv)))),elapsed=time.time()-start)
    print(json.dumps(out),flush=True);(here/'odd_degreefive_cov.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':audit()
