"""Exact weighted divergence gauge transferred from Gaussian to actual quartic Gibbs.
Only deterministic/scrambled known-density quadrature and algebra checks, no physical data."""
from passive_split_poisson_qmc import *
from static_active_triad_hodge import setup
from collections import defaultdict
from functools import lru_cache

@lru_cache(None)
def primal_gauge(cam,rates):
    x=sy.symbols('x:6',real=True);a=np.repeat(rates,2)
    z=[(x[2*i]+sy.I*x[2*i+1])/(np.sqrt(2)*S[i])for i in range(3)]
    n=CLOSURE[cam];kk=abs(n);c=sy.expand(sy.re(sy.prod((z[i]if n[i]>0 else sy.conjugate(z[i]))**int(kk[i])for i in range(3))))
    rad=[(x[2*i]**2+x[2*i+1]**2)/(2*S[i]**2)for i in range(3)];om=np.dot(kk,rates)
    out=[]
    for i in range(3):
        f=rad[i];alpha=(om-2*rates[i])/(om+2*rates[i]);beta=4*D[i]*(1+alpha*(1+kk[i]))/om
        psi=alpha*f*c+beta*c
        W=[sy.expand(f*sy.diff(c,v)-c*sy.diff(f,v))for v in x]
        F0=[sy.expand(w-sy.diff(psi,v))for w,v in zip(W,x)]
        U=[]
        for j,fj in enumerate(F0):
            R=defaultdict(float,{m:float(v)for m,v in sy.Poly(fj,*x).terms()});sol={}
            # triangular inverse of H0+a_j on polynomial monomials
            for d in range(max(map(sum,R),default=0),-1,-1):
                for m in list(R):
                    if sum(m)!=d or abs(R[m])<1e-18:continue
                    val=R[m]/(np.dot(a,m)+a[j]);sol[m]=val
                    for k in range(6):
                        if m[k]>=2:
                            q=list(m);q[k]-=2;R[tuple(q)]+=val*m[k]*(m[k]-1)
            U.append(sum(v*sy.prod(x[k]**m[k]for k in range(6))for m,v in sol.items()))
        Sij=[[sy.diff(U[j],x[k])-sy.diff(U[k],x[j])for j in range(6)]for k in range(6)]
        # check weighted divergence identity as polynomials
        maxerr=0.
        for j in range(6):
            chk=sy.expand(sum(sy.diff(Sij[j][k],x[k])-a[k]*x[k]*Sij[j][k]for k in range(6))-F0[j])
            maxerr=max(maxerr,max([abs(float(v))for _,v in sy.Poly(chk,*x).terms()]+[0.]))
        assert maxerr<1e-8,maxerr
        # optional gradient corrections: low closure × radial powers, all genuine potential gradients.
        fs=[c]+[c*r for r in rad]+[c*rad[j]*rad[l]for j in range(3)for l in range(j,3)]
        gs=[[sy.diff(f,v)for v in x]for f in fs]
        out.append((sy.lambdify(x,sum(Sij,[])+sum(gs,[]),modules='numpy',cse=True),maxerr))
    return out

def primal_eval(M,X,P,cam):
    ids=[M.idx[p]for p in CAM[cam]];rates=tuple(float(M.K[i]+M.m[0])for i in ids)
    x=to_real(X[:,ids])*np.sqrt(2);db=to_real(P[:,ids]+X[:,ids]*np.array(rates))*np.sqrt(2)
    f=[];G=[]
    for fun,er in primal_gauge(cam,rates):
        y=np.stack([np.broadcast_to(q,(len(X),))for q in fun(*x.T)],axis=1)
        Sij=y[:,:36].reshape(len(X),6,6);g=y[:,36:].reshape(len(X),-1,6)
        # F_mu=F_0+S δb. R_flux=W-grad psi-F_mu=-S δb.
        f.append(-np.einsum('nij,nj->ni',Sij,db));G.append(g)
    return np.stack(f,1),np.stack(G,1)

def dual_setup(M):
    ip,iq,il,coeff,starts,cact=setup(M);a=M.K+M.m[0]
    # coeff[1] is weighted by a_i, hence exact Gaussian gradient projection.
    T=cact-coeff[1];U=T/(a[ip]+a[iq]+a[il])
    # centered Wick mean of zero mode
    take=ip==M.i0;mean=np.sum(T[take]/a[iq[take]])
    orderq=np.argsort(iq,kind='stable');qq=iq[orderq];qs=np.r_[0,np.flatnonzero(np.diff(qq))+1];assert len(qs)==M.N
    return ip,iq,il,T,U,starts,orderq,qs,mean,coeff
def dual_S(M,X,d,pre):
    ip,iq,il,T,U,starts,orderq,qs,mean,c=pre
    forward=np.add.reduceat(2*U[None]*d[:,iq]*X[:,il],starts,axis=1)
    adj=np.add.reduceat((2*U[None]*d[:,ip]*X[:,il].conj())[:,orderq],qs,axis=1)
    return adj-forward
def check_dual(M,pre):
    ip,iq,il,T,U,starts,oq,qs,mean,c=pre;n=M.N;v=np.arange(n)-M.i0
    X=(.002*np.cos(v)+.003j*np.sin(v))[None,:];a=M.K+M.m[0]
    F=np.add.reduceat(T[None]*X[:,iq]*X[:,il],starts,axis=1);F[:,M.i0]-=mean
    # S linear in X, ordinary derivative divergence computed from all orthonormal real basis vectors.
    div=np.zeros_like(X)
    for i in range(M.i0,n):
        for z in ([1.]if i==M.i0 else [1/np.sqrt(2),1j/np.sqrt(2)]):
            E=np.zeros_like(X);E[:,i]=z;E[:,n-1-i]=np.conj(z)
            div+=dual_S(M,E,E,pre)
    pred=div+dual_S(M,X,-a*X,pre)
    er=np.max(abs(F-pred));assert er<2e-8,er
    print('Gaussian dual div S exact algebra err',M.R,er,flush=True)
def dual_eval(M,X,P,pre):
    ip,iq,il,T,U,starts,oq,qs,mean,C=pre
    a=M.K+M.m[0];db=P+a*X
    f=-dual_S(M,X,db,pre)
    # genuine gradient correction bank: symmetric cubic+constant plus quintic grad(Φ_i ||X||²).
    prod=X[:,iq]*X[:,il]
    G=np.stack([np.add.reduceat(prod*v[None,:],starts,axis=1)for v in C],axis=1)
    const=np.zeros_like(X);const[:,M.i0]=1
    potential=np.einsum('nki,ni->nk',G,X.conj()).real/3
    norm=np.sum(abs(X)**2,axis=1)
    higher=norm[:,None,None]*G+2*potential[:,:,None]*X[:,None,:]
    return f,np.concatenate([G,const[:,None],higher],axis=1)
def accum(M,X,pre):
    items=[]
    for i in range(0,len(X),6):
        Y=X[i:i+6];B=drift(M,Y);P,_=decompose(M,Y,B)
        p=[primal_eval(M,Y,P,cam)for cam in CAM];F=np.stack([x[0]for x in p],axis=1);G=np.stack([x[1]for x in p],axis=1)
        pq=np.concatenate([F[...,None,:],G],axis=3)
        pq=np.einsum('ncpki,ncpli->ncpkl',pq,pq)
        F,G=dual_eval(M,Y,P,pre);Dq=np.concatenate([F[:,None],G],axis=1);dq=(Dq@Dq.conj().transpose(0,2,1)).real
        items.append((pq,dq))
    return tuple(np.concatenate([a[k]for a in items])for k in range(2))
def fit(C):
    s=np.sqrt(np.maximum(1e-30,np.diagonal(C[1:,1:])));D=C[1:,1:]/s[:,None]/s[None,:]
    return np.linalg.solve(D+1e-4*np.eye(len(D)),C[0,1:]/s)/s
def rms(C,b):
    v=np.r_[1.,-b];return float(np.sqrt(max(0,v@C@v)))
def main(R):
    M=FieldStrang(R,PARAM[R][0],0.,H).model;pre=dual_setup(M);check_dual(M,pre)
    panels=[]
    for seed in ROOTS:
        X,lw,m=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw))
        P,Dq=accum(M,X,pre);panels.append((np.einsum('n,ncpij->cpij',w,P),np.einsum('n,nij->ij',w,Dq)))
    out=[]
    for held in range(2):
        p,d=panels[held];pt,dt=panels[1-held];beta=fit(dt);dual0=np.sqrt(d[0,0]);dual=rms(d,beta);rows=[]
        for cam in range(2):
            row=[]
            for i in range(3):
                b=fit(pt[cam,i]);old=np.sqrt(p[cam,i,0,0]);new=rms(p[cam,i],b)
                row.append(dict(primal_raw=float(old),primal_fit=new,dual_raw=float(dual0),dual_fit=dual,raw_product=float(old*dual0),fit_product=float(new*dual),primal_beta=b.tolist()))
            rows.append(row)
        out.append(dict(held=held,dual_beta=beta.tolist(),results=rows))
        print(R,held,'dual raw/fit',dual0,dual,'B products',[q['fit_product']for q in rows[1]],'A products',[q['fit_product']for q in rows[0]],flush=True)
    (HERE/f'R{R}_passive_gaussian_hodge_flux.json').write_text(json.dumps(dict(R=R,scope='exact weighted divergence gauge, known passive Gibbs QMC plug-in; no actual new physical acquisition or strict population cert',roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
