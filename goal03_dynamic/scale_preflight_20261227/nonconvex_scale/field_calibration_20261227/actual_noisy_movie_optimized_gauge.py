"""Minimize actual score-defect paired curl residual W-grad psi-delta_b S in bounded noisy trial.
Frozen other static root; no sign fit, no physical acquisition."""
from actual_noisy_movie_current_gauge import *

def bank(G,Y,X,P,act,h,j,cam,dat):
    ids=[G.idx[p]for p in CAM[cam]];a=tuple(map(float,G.K[ids]+G.m[0]));x=to_real(X[:,ids]/S);xx=np.sqrt(2)*to_real(X[:,ids]);n=np.asarray(CLOSURE[cam]);k=abs(n);sc=np.repeat(np.sqrt(2)*S,2)
    # drift differences in physical orthonormal coordinates
    db=np.sqrt(2)*to_real((P[:,ids]+act[:,ids]+Y[:,ids]*np.array(a)));jt=np.sqrt(2)*to_real(j[:,ids])
    Q,_,Jrow,_=rows(G,Y,cam,0.);Jlow=Jrow@Q.T
    z=x[:,0::2]+1j*x[:,1::2];rr=abs(z)**2;zz=np.where(n>0,z,z.conj());vv=zz**k;c=np.prod(vv,1).real
    gc=np.zeros_like(x);grr=np.zeros((len(x),3,6))
    for l in range(3):
        v=k[l]*zz[:,l]**(k[l]-1)*np.prod(vv[:,np.arange(3)!=l],1);gc[:,2*l]=v.real;gc[:,2*l+1]=(1j*np.sign(n[l])*v).real
        grr[:,l,2*l:2*l+2]=2*x[:,2*l:2*l+2]/sc[2*l:2*l+2]
    gc/=sc;omega=np.dot(k,a);U,R,A,B,en,Sup,L,Grad=dat
    W=np.einsum('t,tnpi->npi',ws,U[::-1,:,:3,None]*Grad[:,:,3,None,:]-U[:,:,3,None,None]*Grad[::-1,:,:3])
    out=[]
    for i,(fun,er) in enumerate(primal_gauge(cam,a)):
        v=np.stack([np.broadcast_to(q,(len(x),))for q in fun(*xx.T)],1);S0=v[:,:36].reshape(len(x),6,6)
        fr=rr[:,i];gr=grr[:,i];W0=fr[:,None]*gc-c[:,None]*gr
        al=(omega-2*a[i])/(omega+2*a[i]);be=4*D[i]*(1+al*(1+k[i]))/omega;gp=al*(fr[:,None]*gc+c[:,None]*gr)+be*gc
        D0=W0-gp+np.einsum('nij,nj->ni',S0,db);cj=-np.einsum('nij,nij->n',S0,Jlow)
        # delta_b S = scale*delta_b S0 + S0 grad scale.
        cand=[];curl=[]
        rad=[np.ones(len(x))]+[rr[:,j]for j in range(3)];rg=[np.zeros_like(x)]+[grr[:,j]for j in range(3)]
        for qe in (.1,.25,.5):
            e=T*np.exp(-qe*rr.sum(1));ge=-2*qe*x*e[:,None]/sc
            for v0,g0 in zip(rad,rg):
                mult=e*v0;gm=ge*v0[:,None]+e[:,None]*g0
                cand.append(mult[:,None]*D0+np.einsum('nij,nj->ni',S0,gm));curl.append(mult*cj)
            rad2=rad+[rr[:,j]**2 for j in range(3)];rg2=rg+[2*rr[:,j,None]*grr[:,j]for j in range(3)]
            for v0,g0 in zip(rad2,rg2):
                mult=e*v0;gm=ge*v0[:,None]+e[:,None]*g0
                cand.append(mult[:,None]*gc+c[:,None]*gm);curl.append(np.zeros(len(x)))
        # residual W-grad psi-delta_b S. Then point = curl + j_t·residual (j_t·S j_t=0).
        V=np.stack([W[:,i]]+cand,1);C=V@V.transpose(0,2,1);cur=np.stack([np.zeros(len(x))]+curl,1);J=np.einsum('nki,ni->nk',V,jt)
        out.append((C,cur,J))
    return tuple(np.stack([v[k]for v in out],1)for k in range(3))
def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];prev=json.loads((HERE/f'R{R}_actual_movie_noisy_ou_score_defect.json').read_text())['roots'];panels=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            j=F0-np.einsum('k,nki->ni',d,grad);h=j-act;qd=fd-np.einsum('k,nki->ni',d,Q);r=qd+dual_S(G,y,h,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,h))
            dat=[evaluate(M,G,y,x,P,act,j,cam,ts)for cam in CAM];rows0.append([bank(G,y,x,P,act,h,j,cam,q)for cam,q in zip(CAM,dat)]);sc.append(np.sum(abs(r)**2,1))
        arr=[np.concatenate([np.stack([q[i]for q in rr],1)for rr in rows0])for i in range(3)];panels.append((arr,np.sqrt(np.concatenate(sc).mean()),rec['sha256']));print(R,k,'evaluated',flush=True)
    out=[]
    for k,((C,S,J),score,sha) in enumerate(panels):
        train=panels[1-k][0][0].mean(0);b=np.stack([[fit(v)for v in row]for row in train]);coef=np.concatenate([np.ones((*b.shape[:2],1)),-b],2)
        q2=np.maximum(0,np.einsum('cpk,ncpkl,cpl->ncp',coef,C,coef));curr=np.einsum('cpk,ncpk->ncp',b,S[:,:,:,1:])+np.einsum('cpk,ncpk->ncp',coef,J)
        ph=curr.mean(0);se=curr.reshape(N,-1,2,3).mean(1).std(0,ddof=1)/np.sqrt(N);err=score*np.sqrt(q2.mean(0));pe=np.array([[v['new']for v in c]for c in prev[k]['results']]);te=err+pe;fourth=np.array(prev[k]['observed_fourth']);den=4*np.sqrt(fourth[:,:3]*fourth[:,3,None]);l=np.maximum(abs(ph)-te,0)**2/den;l2=np.maximum(abs(ph)-te-2*se,0)**2/den
        print(R,k,'B',ph[1],err[1],pe[1],se[1],'l μnat',l[1]*1e6,l2[1]*1e6,flush=True);out.append(dict(root=SEEDS[R][k],sha=sha,score=float(score),beta=b.tolist(),point=ph.tolist(),chain_SE=se.tolist(),current_error=err.tolist(),propagation=pe.tolist(),nominal_KL_lower=l.tolist(),minus2SE=l2.tolist(),nominal_sign=(abs(ph)>te).tolist()))
    (HERE/f'R{R}_actual_noisy_movie_optimized_gauge.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='bounded noisy witness optimized exact curl residual on opposite approved static root; old static nominal only, no strict KL or acquisition',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
