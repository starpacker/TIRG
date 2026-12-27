"""Second Gaussian Hodge gauge on actual finite-drive current residual. No trajectory acquisition."""
from static_finite_gap_shell_krylov import *
from static_actual_curl_gauge import *
from passive_gaussian_hodge_flux import *
from functools import lru_cache
@lru_cache(None)
def primal_gauge_differential(cam,rates):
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
        flatten=sum(Sij,[])
        deriv=[sy.diff(v,q)for v in flatten for q in x]
        L=[sum(sy.diff(v,q,2)-a[j]*q*sy.diff(v,q)for j,q in enumerate(x))for v in flatten]
        out.append((sy.lambdify(x,flatten+deriv+L+sum(gs,[]),modules='numpy',cse=True),maxerr))
    return out

def component_ou(M,X,B,cam):
    V=-(M.K+M.m[0])*X
    ps=CAM[cam];ids=[M.idx[p]for p in ps];ix=np.arange(M.i0+1,M.N);im=M.N-1-ix
    a=float(M.m[0]-M.rs[0]);N0=len(X)
    Z,_=full_gradient(M,X,cam);zn=np.repeat(2*S*S,2)
    def cv(C):
        o=np.zeros((len(C),M.N),complex);o[:,0]=C[:,M.i0];o[:,1::2]=(C[:,ix]+C[:,im])/np.sqrt(2);o[:,2::2]=1j*(C[:,ix]-C[:,im])/np.sqrt(2);return o
    rows=[(to_real(a*X[:,ids]/S),to_real(a*V[:,ids]/S),np.broadcast_to(a*Z,(N0,*Z.shape)))]
    cuts=sorted(set([45,min(90,int(M.K.max())),int(M.K.max())]));last=[None,None]
    for cut in cuts:
        mask=M.K<=cut;ns=int(mask.sum());Xs=X*mask
        F,KF,FB,KFB=M.field(np.stack([Xs,Xs*M.K,V*mask,V*mask*M.K]))
        p,pb,ab,sq,abv,sqv=M.modes(np.stack([F**3,F*F*FB,F*KF,F*F,FB*KF+F*KFB,F*FB]))
        drs=[to_real(-M.u/6*p[:,ids]/S),to_real(M.g*(ab[:,ids]-.5*M.K[ids]*sq[:,ids])/S)]
        ls=[to_real((-M.u/2*pb[:,ids]-M.u*ns*X[:,ids])/S),to_real(M.g*(abv[:,ids]-M.K[ids]*sqv[:,ids])/S)]
        sh=fftn(F*F,axes=(-3,-2,-1))/M.P**3
        jac=[[],[]]
        for i,p0 in enumerate(ps):
            diff=np.array(p0)-M.keys;inds=np.array([M.idx.get(tuple(v),-1)for v in diff]);cc=np.zeros_like(X);ok=inds>=0;cc[:,ok]=Xs[:,inds[ok]];m=diff%M.P
            Cp=-M.u/2*sh[:,m[:,0],m[:,1],m[:,2]]*mask
            Ca=M.g*(M.K+9*(diff*diff).sum(1)-M.K[ids[i]])*cc*mask
            for j,c in enumerate((Cp,Ca)):
                q=cv(c)/S[i];jac[j].extend([q.real,q.imag])
        for j in range(2):
            cur=(drs[j],ls[j],np.stack(jac[j],axis=1))
            rows.append(cur if last[j] is None else tuple(x-y for x,y in zip(cur,last[j])))
            last[j]=cur
    # exact component sums against previous verified full generator and Jacobian:
    x,b,dr,Ldr,J=parts(M,X,B,cam);_,Jfull=full_gradient(M,X,cam)
    assert np.allclose(sum(q[0]for q in rows),dr,atol=1e-8)
    
    assert np.allclose(sum(q[2]for q in rows),Jfull,atol=1e-8)
    target=to_real((drift_derivative(M,X,V)[:,ids]-M.u*M.N*X[:,ids]+(M.K[ids]+M.m[0])*V[:,ids])/S)
    assert np.allclose(sum(q[1]for q in rows),target,atol=1e-7)
    return x,b,Z,zn,rows,cuts
def realfull(M,a):
    v=np.empty((len(a),M.N));v[:,0]=a[:,M.i0].real;v[:,1::2]=np.sqrt(2)*a[:,M.i0+1:].real;v[:,2::2]=np.sqrt(2)*a[:,M.i0+1:].imag;return v
def eval2g(M,X,B,cam):
    ids=[M.idx[p]for p in CAM[cam]];rates=tuple(float(M.K[i]+M.m[0])for i in ids);al=np.repeat(rates,2);sc=np.repeat(np.sqrt(2)*S,2)
    x=to_real(X[:,ids])*np.sqrt(2);db=to_real(B[:,ids]+X[:,ids]*np.array(rates))*np.sqrt(2)
    beta=realfull(M,B+(M.K+M.m[0])*X)
    # Actual curl rows and columns, engineering orthonormal coordinates
    Z,Jd=full_gradient(M,X,cam);Q=sc[:,None]*Z
    Jrow=Jd*sc[None,:,None]
    F=M.field(X);sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
    cols=[]
    for p in CAM[cam]:
        Jp=jac_col(M,X,sq,p);Jm=jac_col(M,X,sq,tuple(-v for v in p))
        i=M.idx[p];j=M.idx[tuple(-v for v in p)]
        Jp[:,i]+=M.K[i]+M.m[0];Jm[:,j]+=M.K[j]+M.m[0]
        cols.extend([realfull(M,(Jp+Jm)/np.sqrt(2)),realfull(M,1j*(Jp-Jm)/np.sqrt(2))])
    Jcol=np.stack(cols,axis=1);curl=Jcol-Jrow
    _,_,_,_,parts0,cuts=component_ou(M,X,B,cam)
    cols=[(dr*sc,Lp*sc,J*sc[None,:,None])for dr,Lp,J in parts0]
    out=[]
    for fun,er in primal_gauge_differential(cam,rates):
        d=np.stack([np.broadcast_to(v,(len(X),))for v in fun(*x.T)],axis=1);S0=d[:,:36].reshape(len(X),6,6);DS=d[:,36:252].reshape(len(X),6,6,6);LS=d[:,252:288].reshape(len(X),6,6);gs=d[:,288:].reshape(len(X),-1,6)
        W=-np.einsum('nij,nj->ni',S0,db)
        cur0=-np.einsum('nij,nij->n',S0,Jrow@Q.T)
        cand=[];curlvals=[]
        for dr,Ldr,J in cols:
            wi=-np.einsum('nij,nj->ni',S0,dr)
            # DS indices i,j, derivative low k; J row j full.
            JW=-np.einsum('nijk,nj,ka->nia',DS,dr,Q)-np.einsum('nij,nja->nia',S0,J)
            Jlow=J@Q.T
            Lw=-np.einsum('nij,nj->ni',LS,dr)-np.einsum('nij,nj->ni',S0,Ldr)-2*np.einsum('nijk,njk->ni',DS,Jlow)
            Hinv=-Lw+al*wi
            Sbeta=np.einsum('nia,ni->na',JW,db)-np.einsum('nia,na,ib->nb',JW,beta,Q)
            # corresponding S1=J_U^T−J_U, coefficient above multiplies true finite-drive residual.
            cand.append(Hinv@Q+Sbeta)
            curlvals.append(-np.einsum('nia,nia->n',JW,curl))
        for j in range(gs.shape[1]):
            cand.append(gs[:,j]@Q);curlvals.append(np.zeros(len(X)))
        V=np.stack([W@Q]+cand,axis=1)
        C=V@V.transpose(0,2,1)
        out.append((C,np.stack([cur0]+curlvals,axis=1)))
    return tuple(np.stack([a[i]for a in out],axis=1)for i in (0,1))
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;tri=json.loads((HERE/f'R{R}_static_active_triad_hodge.json').read_text())['roots'];Q=[];pins=[]
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];ch=[]
        for c in range(N):
            X=snap[1,::3,c,:];rows=[]
            for j in range(0,len(X),6):
                Y=X[j:j+6];B=drift(M,Y);rows.append([eval2g(M,Y,B,cam)for cam in CAM])
            ch.append([np.concatenate([np.stack([o[i]for o in z])for z in rows],axis=1)for i in range(2)])
        Q.append([np.stack([c[k]for c in ch])for k in range(2)])
    out=[]
    for held in range(2):
        cp=Q[1-held][0].mean((0,2));c=Q[held][0].mean((0,2));cur=Q[held][1].mean((0,2))
        Jup=np.sqrt(np.mean(np.array(tri[held]['coarse_fine_chain_norm2'][1])[:,2]));res=[]
        for cam in range(2):
            val=[]
            for i in range(3):
                coef=fit(cp[cam,i]);raw=np.sqrt(c[cam,i,0,0]);new=rms(c[cam,i],coef)
                curl=cur[cam,i,0]+np.dot(cur[cam,i,1:],coef)
                val.append(dict(curl_point=float(curl),first_curl=float(cur[cam,i,0]),current_error=float(new*Jup),raw_flux=float(raw),new_flux=new,coef=coef.tolist()))
            res.append(val)
        out.append(dict(held=held,results=res))
        print(R,held,'A/B curl/error residual',[[(v['curl_point'],v['current_error'],v['new_flux']/v['raw_flux'])for v in rr]for rr in res],flush=True)
    (HERE/f'R{R}_static_second_hodge_normal_form.json').write_text(json.dumps(dict(R=R,scope='actual finite-drive score-free second antisymmetric Gaussian gauge, static plug-in on independent old unordered roots; no physical acquisition; no strict cert',raw_sha256=pins,roots=out),indent=2)+'\n')
if __name__=='__main__':
    import gzip
    for R in PARAM:main(R)
