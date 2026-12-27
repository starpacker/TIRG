"""Finite .004-gap noisy camera trial: integrated bounded Hodge current estimators.
Only prior approved unordered static samples; no new measurements."""
from actual_movie_noisy_ou_score_defect import *

def params(t,a):
    a=np.asarray(a);v=D/a*(-np.expm1(-2*a*t))+NVAR;den=1+2*QG*v;h=np.exp(-a*t)/den;mvar=v/den;q=QG*np.exp(-2*a*t)/den
    return h,mvar,q,np.prod(den**-1)

def gauge(G,Y,X,P,h,j,cam,dat):
    ids=[G.idx[p]for p in CAM[cam]];a=G.K[ids]+G.m[0];a=tuple(map(float,a));x=to_real(X[:,ids]/S);xx=np.sqrt(2)*to_real(X[:,ids]);n=np.asarray(CLOSURE[cam]);k=abs(n)
    # real engineering orthonormal low coordinates
    db=np.sqrt(2)*to_real((P[:,ids]-h[:,ids]+Y[:,ids]*np.array(a)));jt=np.sqrt(2)*to_real(j[:,ids]);sc=np.repeat(np.sqrt(2)*S,2)
    Q,_,Jrow,_=rows(G,Y,cam,0.) # only Jrow used; the physical active Jacobian independent of mean.
    Jlow=Jrow@Q.T
    z=x[:,0::2]+1j*x[:,1::2];rr=abs(z)**2;zz=np.where(n>0,z,z.conj());vv=zz**k;c=np.prod(vv,1).real
    gc=np.zeros_like(x)
    for l in range(3):
        v=k[l]*zz[:,l]**(k[l]-1)*np.prod(vv[:,np.arange(3)!=l],1);gc[:,2*l]=v.real;gc[:,2*l+1]=(1j*np.sign(n[l])*v).real
    gc/=sc;omega=np.dot(k,a)
    U,R,A,B,en,Sup,L,Grad=dat
    out=[]
    for i,(fun,er) in enumerate(primal_gauge(cam,a)):
        v=np.stack([np.broadcast_to(q,(len(x),))for q in fun(*xx.T)],1);S0=v[:,:36].reshape(len(x),6,6)
        fr=rr[:,i];gr=np.zeros_like(x);gr[:,2*i:2*i+2]=2*x[:,2*i:2*i+2];gr/=sc;W0=fr[:,None]*gc-c[:,None]*gr
        al=(omega-2*a[i])/(omega+2*a[i]);be=4*D[i]*(1+al*(1+k[i]))/omega
        psi=al*fr*c+be*c;gp=al*(fr[:,None]*gc+c[:,None]*gr)+be*gc
        qm=np.zeros_like(x);Smj=np.zeros_like(x);Ft=np.zeros_like(x);curl=np.zeros(len(x))
        for it,(s,wt) in enumerate(zip(ts,ws)):
            hf,vf,qf,cf=params(T-s,a);hc,vc,qc,cc=params(s,a);qs=qf+qc
            base=cf*cc*np.prod(hc**k)*np.exp(-rr@qs)
            ms=base*hf[i]**2;mc=base*(2*vf[i]-2*D[i]/a[i]-2*NVAR[i])
            lg=-2*x*np.repeat(qs,2)/sc
            gm=ms[:,None]*lg;gmc=mc[:,None]*lg
            W=U[-1-it,:,i,None]*Grad[it,:,3]-U[it,:,3,None]*Grad[-1-it,:,i]
            gpsi=ms[:,None]*gp+mc[:,None]*gc+psi[:,None]*gm+c[:,None]*gmc
            dS=ms[:,None]*(W0-gp+np.einsum('nij,nj->ni',S0,db))+np.einsum('nij,nj->ni',S0,gm)
            q=W-gpsi-dS
            qm+=wt*q;Smj+=wt*ms[:,None]*np.einsum('nij,nj->ni',S0,jt);Ft+=wt*(W-gpsi);curl-=wt*ms*np.einsum('nij,nij->n',S0,Jlow)
        p0=np.einsum('ni,ni->n',jt,Ft);pc=curl+np.einsum('ni,ni->n',jt,qm)
        out.append(np.stack([p0,pc,np.sum(qm*qm,1),np.sum((Smj-qm)**2,1),curl],1))
    return np.stack(out,1)

def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];prev=json.loads((HERE/f'R{R}_actual_movie_noisy_ou_score_defect.json').read_text())['roots'];panels=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[];controls=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            j=F0-np.einsum('k,nki->ni',d,grad);h=j-act;qd=fd-np.einsum('k,nki->ni',d,Q);r=qd+dual_S(G,y,h,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,h))
            dat=[evaluate(M,G,y,x,P,act,j,cam,ts)for cam in CAM];cz=np.stack([make_trial(q)[1]for q in dat],1)
            rows0.append(np.stack([gauge(G,y,x,P,h,j,cam,q)for cam,q in zip(CAM,dat)],1));controls.append(cz);sc.append(np.sum(abs(r)**2,1))
        panels.append((np.concatenate(rows0),np.concatenate(controls),np.sqrt(np.concatenate(sc).mean()),rec['sha256']));print(R,k,'data evaluated',flush=True)
    out=[]
    for k,(arr,ctrl,score,sha) in enumerate(panels):
        tr,tc,_,_=panels[1-k];results=[]
        for c in range(2):
            bym=[]
            for method in range(2):
                # Use independent-root zero-expectation stationary tensor CV only.
                beta=fit0(tr[:,c,:,method],tc[:,c]);pt=arr[:,c,:,method]-np.einsum('npd,pd->np',ctrl[:,c],beta)
                point=pt.mean(0);se=pt.reshape(N,-1,3).mean(1).std(0,ddof=1)/np.sqrt(N);err=score*np.sqrt(arr[:,c,:,2+method].mean(0));pe=np.array([x['new']for x in prev[k]['results'][c]]);total=err+pe
                den=4*np.sqrt(np.array(prev[k]['observed_fourth'][c][:3])*prev[k]['observed_fourth'][c][3])
                bym.append(dict(method=['direct','curl'][method],point=point.tolist(),raw=arr[:,c,:,method].mean(0).tolist(),chain_SE=se.tolist(),current_error=err.tolist(),propagation=pe.tolist(),total_error=total.tolist(),nominal_KL_lower=(np.maximum(abs(point)-total,0)**2/den).tolist(),minus2SE=(np.maximum(abs(point)-total-2*se,0)**2/den).tolist(),nominal_sign=(abs(point)>total).tolist()))
            results.append(bym)
        print(R,k,results[1],flush=True);out.append(dict(root=SEEDS[R][k],sha=sha,score=float(score),results=results))
    (HERE/f'R{R}_actual_noisy_movie_current_gauge.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='exact integrated bounded trial current gauge plus score-defect parabolic propagation; only old static nominal and two-frame noisy witness',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 4)
