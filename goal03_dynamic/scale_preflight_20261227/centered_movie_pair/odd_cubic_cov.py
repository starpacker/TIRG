"""Exact conditional cubic×cubic covariance for polygonal Stratonovich log.
Rank 3 cancels under time reversal, rank 1 and 2 explicitly contracted.
"""
from endpoint_score_control import *
import itertools
Tri=[];co=[];lin=np.zeros(N)
for x in range(0,len(raw[1]),16):
    n,idx,c=struct.unpack('<B5s2xd',raw[1][x:x+16])
    if n==1:lin[idx[0]]+=c
    elif n==3:
        k=list(idx[:3]);Tri.append(k);co.append(c)
        for i,j in itertools.combinations(range(3),2):
            if k[i]+k[j]==122:lin[k[3-i-j]]-=c/q[k[i]]
    else:raise ValueError(n)
T=np.array(Tri);coef=np.array(co)
k,i=np.nonzero(mask);j=safe[k,i]
# D_o(k) times DeltaY(-k), with ordered pair i,j.
D=np.column_stack([i,j,122-k]);dc=dk[k,i]
base=np.zeros(N);base[61]=-(b+b**3/6)

def coeff_endpoint(M,v):
    B=len(M);t1=np.broadcast_to(lin,(B,N)).astype(complex).copy();t2=np.zeros((B,N,N),complex)
    for a in range(3):
        bb,cc=[x for x in range(3)if x!=a]
        k,l,m=T[:,a],T[:,bb],T[:,cc]
        term=coef[None]*(M[:,l]*M[:,m]+(l+m==122)[None]*v[l][None])
        for b0 in range(B):np.add.at(t1[b0],k,term[b0])
        term=.5*coef[None]*M[:,k]
        for b0 in range(B):
            np.add.at(t2[b0],(l,m),term[b0]);np.add.at(t2[b0],(m,l),term[b0])
    return t1,t2

def project(M,C,include_rank2=True):
    n=len(M)-1;B=M.shape[1]
    endpoints=[0,n]
    t1=[];t2=[]
    for e in endpoints:
        t,u=coeff_endpoint(M[e],C[:,e,e]);t1.append(t/2);t2.append(u/2)
    def V1(t,k):
        return sum(C[k,t,e][None]*t1[a][:,122-k] for a,e in enumerate(endpoints))
    def V2(t,s,k,l):
        return sum(2*C[k,t,e][None]*C[l,s,e][None]*t2[a][:,122-k,122-l]for a,e in enumerate(endpoints))
    def cubic(T,coef,times):
        a=np.zeros(B,complex)
        for z in range(3):
            x,y=[m for m in range(3)if m!=z]
            k,l,m=T[:,z],T[:,x],T[:,y];j,p,s=times[z],times[x],times[y]
            a+=np.sum(coef[None]*V1(j,k)*(M[p][:,l]*M[s][:,m]+(l+m==122)[None]*C[l,p,s][None]),axis=1)
            if include_rank2:a+=np.sum(coef[None]*M[j][:,k]*V2(p,s,l,m),axis=1)
        return a
    A=.5*(cubic(T,coef,[0,0,0])-cubic(T,coef,[n,n,n]))
    kk=np.arange(N)
    A+=.5*np.sum((V1(0,kk)-V1(n,kk))*lin[None],axis=1)
    A+=.5*np.sum((V1(n,kk)-V1(0,kk))*base[None],axis=1)
    for p in range(n):
        z=p+1
        for u,v,w in [(p,p,1/3),(z,z,1/3),(p,z,1/6),(z,p,1/6)]:
            A+=.5*w*(cubic(D,dc,[u,v,z])-cubic(D,dc,[u,v,p]))
    assert np.max(abs(A.imag))<1e-10
    return A.real

def direct(Y):
    X=Y[:-1];W=Y[1:];d=W-X
    ze=.5-.5/np.sqrt(3);_,o1=centered_drift(X+ze*d);_,o2=centered_drift(W-ze*d)
    P0=part(Y[0],1);PT=part(Y[-1],1)
    A=.5*(P0-PT+np.sum(dot((o1+o2)/2,d),axis=0))
    return A,.5*(P0+PT)

def audit():
    rng=np.random.default_rng(202612270512);dt=.002;n=round(.016/dt);_,Pc=camera_operator(dt);C=covariances(dt)
    x=realnoise(rng,1);z=np.array([realnoise(rng,1)for _ in range(n)]);eta=np.array([realnoise(rng,1)[:,obs]for _ in range(5)])
    s,p,e=projection(x,z,eta,'camera',Pc);M=oupath(s,p,dt)
    start=time.time();p=project(M,C);p1=project(M,C,False)
    # time reversal and zero camera residual exact
    pr=project(M[::-1],C);pzero=project(np.zeros_like(M),C)
    print('pred',p,p1,'reversal',pr,'zero-visible',pzero,'elapsed',time.time()-start,flush=True)
    assert np.max(abs(p+pr))<1e-10 and np.max(abs(pzero))<1e-10
    vals=[]
    for j in range(64):
        B=16;hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        a,b0,c=projection(hx,hz,he,'camera',Pc);H=oupath(hx-a,hz-b0,dt)
        # paired hidden time reversal plus global sign: exact conditional zero mean individually.
        A,T0=direct(M+H);Ar,Tr=direct(M+H[::-1]);Am,Tm=direct(M-H);Arm,Trm=direct(M-H[::-1])
        vals.append((A*T0+Ar*Tr+Am*Tm+Arm*Trm)/4)
    vv=np.concatenate(vals);out=dict(scope='exact conditional rank 1/2 of odd cubic polygon log times symmetric endpoint odd potential; rank3 cancels by reversal; numerical development',seed=202612270512,dt=dt,pred=float(p[0]),rank1=float(p1[0]),rank2=float(p[0]-p1[0]),reversal=float(pr[0]),zero_visible=float(pzero[0]),MC=float(vv.mean()),MC_SE=float(vv.std(ddof=1)/np.sqrt(len(vv))),z=float((vv.mean()-p[0])/(vv.std(ddof=1)/np.sqrt(len(vv)))),elapsed=time.time()-start)
    (here/'odd_cubic_cov.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':audit()
