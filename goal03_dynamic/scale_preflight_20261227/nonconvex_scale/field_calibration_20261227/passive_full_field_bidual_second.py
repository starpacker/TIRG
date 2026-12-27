"""Full H passive first activity response with independently fitted second gauges on both fields.
No physical acquisitions; mathematical quadrature only."""
from passive_full_field_dual_second import *

def main(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre)
    dual=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots']
    primal=json.loads((HERE/f'R{R}_passive_finite_field_second_gauge.json').read_text())['roots']
    out=[]
    for k,root in enumerate(ROOTS):
        d=np.array(dual[k]['beta']);p=np.array(primal[k]['beta'])
        X,Y,lw=proposal_shift(M,H0,m,mu,10,root);vals=[]
        for i in range(0,len(X),8):
            x=X[i:i+8];y=Y[i:i+8];P,_=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre)
            ip,iq,il,T,U,starts,oq,qs,mean,C=pre
            F0=np.add.reduceat(T[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            j=F0-np.einsum('k,nki->ni',d,grad);df=fd-np.einsum('k,nki->ni',d,Q)
            j=realfull(G,j);dn=np.sum(abs(df)**2,1)
            rows=[calc(G,y,P,cam,mu,j)for cam in CAM]
            C,S,J=[np.stack([q[k]for q in rows],1)for k in range(3)]
            b=np.concatenate([np.ones((*p.shape[:2],1)),-p],2)
            q_p=np.einsum('cpk,ncpkl,cpl->ncp',b,C,b)
            coeff=S[:,:,:,0]+np.einsum('cpk,ncpk->ncp',p,S[:,:,:,1:])+np.einsum('cpk,ncpk->ncp',b,J)
            vals.append((coeff,q_p,dn))
        v,P,D=[np.concatenate([q[i]for q in vals])for i in range(3)];lev=[]
        for count in (256,512,1024):
            w=np.exp(lw[:count]-logsumexp(lw[:count]));co=np.einsum('n,ncp->cp',w,v[:count]);P0=np.sqrt(np.einsum('n,ncp->cp',w,P[:count]));D0=np.sqrt(w@D[:count]);err=P0*D0
            lev.append(dict(nodes=count,ESS=float(1/(w@w)),co=co.tolist(),err=err.tolist(),primal=P0.tolist(),dual=float(D0),nominal_separate=(abs(co)>err).tolist(),margin=(abs(co)-err).tolist()))
        print(R,k,lev[-1],flush=True);out.append(dict(held=k,levels=lev))
    (HERE/f'R{R}_passive_full_field_bidual_second.json').write_text(json.dumps(dict(R=R,H=H0,m=m,mu=mu,scope='known passive full H, weak activity; frozen primal and dual 2nd Hodge gauges, 1024-node independent held QMC plug-ins; not finite activity, not strict moment enclosure',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
