"""Weak B interacting-passive coefficient with exact dual flux defect product.
Frozen 512-node training gradients, larger same independent QMC held refinement; no new physical acquisition."""
from passive_gaussian_hodge_flux import *

def eval_trial(M,Y,P,pre,primbeta,dualbeta):
    ip,iq,il,T,U,starts,oq,qs,mean,C=pre
    prod=Y[:,iq]*Y[:,il];F0=np.add.reduceat(T[None]*prod,starts,axis=1);F0[:,M.i0]-=mean
    Fd,Gd=dual_eval(M,Y,P,pre);j=F0-np.einsum('k,nki->ni',dualbeta,Gd);df=Fd-np.einsum('k,nki->ni',dualbeta,Gd)
    out=[];pr=[];old=[]
    for cam in CAM:
        ids=[M.idx[p]for p in CAM[cam]];rates=tuple(float(M.K[i]+M.m[0])for i in ids);z=to_real(Y[:,ids]/S)
        jj=to_real(j[:,ids])*np.sqrt(2);Fp,Gp=primal_eval(M,Y,P,cam)
        F0p=[]
        for q,fun in enumerate(basis(cam,rates)):
            # radial-closure positions in PAIRS
            if PAIRS[q][1]!=3:continue
            v=np.stack([np.broadcast_to(w,(len(Y),))for w in fun(*z.T)],axis=1)[:,:6]/np.repeat(np.sqrt(2)*S,2)
            F0p.append(v)
        F0p=np.stack(F0p,1)
        k=list(CAM).index(cam);W=F0p-np.einsum('pr,npri->npi',primbeta[k],Gp)
        Q=Fp-np.einsum('pr,npri->npi',primbeta[k],Gp)
        old.append(np.einsum('ni,npi->np',jj,W));pr.append(np.sum(Q*Q,axis=2))
        # Exact integration-by-parts pricing of divergence-free primal flux:
        # <β,Fμ>= - <S, ∇β>; passive conservative Jacobian symmetric, so full Jacobian fine.
        B=drift(M,Y);_,_,_,_,J=parts(M,Y,B,cam);s=np.repeat(np.sqrt(2)*S,2);Jx=J*s[None,:,None]/s[None,None,:]
        xx=to_real(Y[:,ids])*np.sqrt(2);curl=[]
        for fun,er in primal_gauge(cam,rates):
            v=np.stack([np.broadcast_to(t,(len(Y),))for t in fun(*xx.T)],axis=1);Sij=v[:,:36].reshape(len(Y),6,6)
            curl.append(-np.einsum('nij,nij->n',Sij,Jx))
        out.append(np.stack(curl,1)+np.einsum('ni,npi->np',jj,Q))
    return np.stack(out,1),np.stack(pr,1),np.sum(abs(df)**2,axis=1),np.stack(old,1)
def main(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;pre=dual_setup(M)
    data=json.loads((HERE/f'R{R}_passive_gaussian_hodge_flux.json').read_text())['roots'];out=[]
    for held,root in enumerate(ROOTS):
        beta=np.array(data[held]['dual_beta']);pr=np.array([[q['primal_beta']for q in row]for row in data[held]['results']])
        X,lw,m=proposal(M,11,root);rows=[]
        for j in range(0,len(X),8):
            Y=X[j:j+8];B=drift(M,Y);P,_=decompose(M,Y,B);rows.append(eval_trial(M,Y,P,pre,pr,beta))
        vals=[np.concatenate([q[k]for q in rows],axis=0)for k in range(4)]
        lev=[]
        for count in (512,1024,2048):
            w=np.exp(lw[:count]-logsumexp(lw[:count]));v,p,d,old=vals
            coef=np.einsum('n,ncp->cp',w,v[:count]);p0=np.sqrt(np.einsum('n,ncp->cp',w,p[:count]));d0=np.sqrt(w@d[:count]);err=p0*d0
            lev.append(dict(nodes=count,coefficient=coef.tolist(),raw_coefficient=np.einsum('n,ncp->cp',w,old[:count]).tolist(),variance_ratio=(np.einsum('n,ncp->cp',w,(old[:count]-np.einsum('n,ncp->cp',w,old[:count]))**2)/np.maximum(np.einsum('n,ncp->cp',w,(v[:count]-coef)**2),1e-30)).tolist(),error=err.tolist(),B_nominal_separate=(np.abs(coef[1])>err[1]).tolist()))
        out.append(dict(held=held,quadrature=lev))
        print(R,held,'B coefficient / product',lev[-1]['coefficient'][1],lev[-1]['error'][1],lev[-1]['B_nominal_separate'],flush=True)
    (HERE/f'R{R}_passive_flux_curl_coefficient.json').write_text(json.dumps(dict(R=R,scope='known interacting passive Gibbs QMC with frozen independent flux trial; exact formula, numerical moments nominal; no real active data or trajectory sampling',roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
