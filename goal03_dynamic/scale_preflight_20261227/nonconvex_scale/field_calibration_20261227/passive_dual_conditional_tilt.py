"""Conditional high-mode gap field transfer of exact anchor solenoidal gauge (passive only)."""
from actual_full_field_bidual_product import *

def main(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre)
    eta=9+float(M.rs[0]);gap=json.loads((HERE/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['numeric']['gap'];out=[]
    dual=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots']
    for k,root in enumerate(ROOTS):
        d=np.array(dual[k]['beta']);X,Y,lw=proposal_shift(M,H0,m,mu,9,root);vals=[]
        for i in range(0,len(X),8):
            x=X[i:i+8];y=Y[i:i+8];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            j=F0-np.einsum('k,nki->ni',d,grad);qd=fd-np.einsum('k,nki->ni',d,Q);j0=(j-qd)[:,G.i0].real
            e0=np.broadcast_to(obj.e0,y.shape)
            s0=dual_S(G,y,e0,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,e0))
            vals.append((j0,np.sum(abs(qd)**2,1),np.sum(abs(s0)**2,1),np.sum((qd*s0.conj()).real,1)))
        j0,q2,s2,qs=[np.concatenate([v[k]for v in vals])for k in range(4)];rows=[]
        for delta in (-1.,-.5,0.,.5,1.):
            lw1=lw+delta*X[:,M.i0].real;w=np.exp(lw1-logsumexp(lw1));q=np.sqrt(w@q2);J0=np.sqrt(w@(j0*j0))
            # v = δ_anchor S; exactly conditional-centered zero component. At tilt:
            # P_grad j_t = P_grad(q + v); bound q+|delta|*J0/sqrt(eta).
            rad0=np.sqrt(max(0.,w@(q2-2*delta*qs+delta**2*s2)))
            rad1=q+abs(delta)*J0/np.sqrt(eta);rad2=q+abs(delta)*J0/np.sqrt(gap)
            rows.append(dict(delta=delta,ESS=float(1/(w@w)),q_anchor=float(q),Jzero=float(J0),direct=float(rad0),conditional=float(rad1),global_gap=float(rad2),best=float(min(rad0,rad1))))
        print(R,k,rows,flush=True);out.append(dict(held=k,rows=rows))
    (HERE/f'R{R}_passive_dual_conditional_tilt.json').write_text(json.dumps(dict(R=R,H=H0,scope='known-density nearby passive tilt only; exact conditional-centered gauge source bound, QMC moments nominal',eta=eta,gap=gap,roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
