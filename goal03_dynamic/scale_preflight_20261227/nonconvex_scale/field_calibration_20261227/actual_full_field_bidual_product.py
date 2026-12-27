"""Exact finite-drive score defect times primal flux bound, old approved static fields only.
No new physical trajectories or observations. The tilted reference is a formal gradient, not a claimed density."""
from passive_full_field_dual_second import *
import hashlib

def skew_parts(obj,Y,dr,v):
    G=obj.G;d,Ld,Dd,Dv,De0,trace,F=obj.quantities(Y,dr)
    Sv=obj.S(Y,v)
    Fv,Fs=G.field(np.stack([v,Sv]))
    a,b,c,e=G.modes(np.stack([F*Fv,F**2*Fv,F*Fs,F**2*Fs]))
    Dv=[obj.k*v,2*obj.c2*a,3*obj.c3*b];Ds=[obj.k*Sv,2*obj.c2*c,3*obj.c3*e]
    return np.stack([-obj.Aadj(d[k],v)+Ds[k]+obj.S(v,d[k])+obj.S(Y,Dv[k])for k in range(3)],1)

def calc_act(G,Y,P,cam,mu,j,h,coef):
    n=len(Y);ids=[G.idx[p]for p in CAM[cam]];rates=tuple(float(G.K[i]+G.m[0])for i in ids);al=np.repeat(rates,2)
    x=np.sqrt(2)*to_real(Y[:,ids]);db=np.sqrt(2)*to_real(P[:,ids]+Y[:,ids]*np.array(rates));beta=realfull(G,P+(G.K+G.m[0])*Y)
    Q,cols,Jrow,curl=rows(G,Y,cam,mu);assert np.max(abs(sum(c[0]for c in cols)-db))<1e-7
    out=[];hl=h@Q.T;jl=j@Q.T
    for pair,(fun,er) in enumerate(primal_gauge_differential(cam,rates)):
        d=np.stack([np.broadcast_to(v,(n,))for v in fun(*x.T)],1);S0=d[:,:36].reshape(n,6,6);DS=d[:,36:252].reshape(n,6,6,6);LS=d[:,252:288].reshape(n,6,6);gs=d[:,288:].reshape(n,-1,6)
        W=-np.einsum('nij,nj->ni',S0,db);cur=-np.einsum('nij,nij->n',S0,Jrow@Q.T)
        q=W@Q;Sh=np.einsum('nij,nj->ni',S0,hl)@Q;Sj=np.einsum('nij,nj->ni',S0,jl)@Q
        def skew(JW,v,vl):
            return np.einsum('nia,ni->na',JW,vl)-np.einsum('nia,na,ib->nb',JW,v,Q)
        for k,(dr,Ldr,J) in enumerate(cols):
            wi=-np.einsum('nij,nj->ni',S0,dr);JW=-np.einsum('nijk,nj,ka->nia',DS,dr,Q)-np.einsum('nij,nja->nia',S0,J)
            Lw=-np.einsum('nij,nj->ni',LS,dr)-np.einsum('nij,nj->ni',S0,Ldr)-2*np.einsum('nijk,njk->ni',DS,J@Q.T)
            Hinv=-Lw+al*wi;Sbeta=skew(JW,beta,db)
            q-=coef[pair,k]*(Hinv@Q+Sbeta);cur-=coef[pair,k]*np.einsum('nia,nia->n',JW,curl)
            Sh+=coef[pair,k]*skew(JW,h,hl);Sj+=coef[pair,k]*skew(JW,j,jl)
        for k in range(gs.shape[1]):q-=coef[pair,len(cols)+k]*(gs[:,k]@Q)
        qr=q+Sh
        point=cur+np.einsum('ni,ni->n',j,qr)
        out.append(np.stack([point,np.sum((Sj-qr)**2,1),np.sum(q*q,1),np.sum(qr*qr,1),cur],1))
    return np.stack(out,1)

def main(R,stride=12):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre)
    dual=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];primal=json.loads((HERE/f'R{R}_passive_finite_field_second_gauge.json').read_text())['roots'];out=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots']
        d=np.array(dual[k]['beta']);p=np.array(primal[k]['beta']);ch=[]
        for c in range(N):
            # fixed deterministic stride to avoid redundant expensive static integrations; no ordering information used.
            X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu;rows0=[]
            for i in range(0,len(X),6):
                x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
                fd,Q,grad=obj.bank(y,dr,P,pre)
                ip,iq,il,T,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
                j=F0-np.einsum('k,nki->ni',d,grad);h=j-act;qd=fd-np.einsum('k,nki->ni',d,Q)
                S_h=dual_S(G,y,h,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,h))
                r=qd+S_h
                z=np.stack([calc_act(G,y,P,cam,mu,realfull(G,j),realfull(G,h),p[i])for i,cam in enumerate(CAM)],1)
                rows0.append((z,np.sum(abs(r)**2,1),np.sum(abs(qd)**2,1),np.sum(abs(h)**2,1)))
            ch.append([np.concatenate([v[i]for v in rows0])for i in range(4)])
        z,r,qd,h=[np.concatenate([v[i]for v in ch])for i in range(4)];v=z.mean(0);r0=np.sqrt(r.mean());err=np.sqrt(v[:,:,1])*r0;co=v[:,:,0]
        result=dict(root=seed,raw_sha256=rec['sha256'],samples=len(z),point=co.tolist(),error=err.tolist(),rho_relative_fisher_upper=float(r.mean()),ref_residual_norm=float(r0),passive_gauge_residual_norm=float(np.sqrt(qd.mean())),gradient_norm=float(np.sqrt(h.mean())),primal_unshifted=np.sqrt(v[:,:,2]).tolist(),primal_shifted=np.sqrt(v[:,:,3]).tolist(),curl_only=v[:,:,4].tolist(),nominal_separate=(abs(co)>err).tolist())
        out.append(result);print(R,k,result,flush=True)
    (HERE/(f'R{R}_actual_full_field_bidual_product'+('' if stride==12 else f'_stride{stride}')+'.json')).write_text(json.dumps(dict(R=R,H=H0,scope='exact finite-active score defect product, plug-in old approved unordered fine static snapshots; no new acquisition, no population bounds, no five-frame KL',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 12)
