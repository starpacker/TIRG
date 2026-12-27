"""Bounded correction to exact noisy OU trial; fit true residual not stationary generator covariance.
Old unordered static root cross-validation only."""
from actual_noisy_movie_galerkin_score import *

def fit_corr(dat,ou,a,rev=False):
    F,L,J,gr,sup,co,s0=dat;U,R,A,B,en,Sup,LU,Grad=ou
    alpha=np.r_[2*np.asarray(a),np.dot(abs(CLOSURE[datacam]),a)] if False else a
    k=-np.expm1(-ts[:,None]*alpha)/alpha;kp=np.exp(-ts[:,None]*alpha)
    out=[]
    for i in range(4):
        lf=L-2*J if rev else L;r=R[:,:,i]+2*A[:,:,i] if rev else R[:,:,i]
        P=kp[:,i,None,None]*F[None]-k[:,i,None,None]*lf[None]
        # Frozen time weighted residual LS. Standardize by integrated design norms.
        W=ws/T
        C=np.einsum('t,tni,tnj->ij',W,P,P)/len(F);rhs=-np.einsum('t,tni,tn->i',W,P,r)/len(F)
        s=np.maximum(np.sqrt(np.diag(C)),1e-12);G=C/s[:,None]/s[None,:]
        # Penalize extremely large analytic bounded gradients; no sign in objective.
        reg=1e-3*np.eye(len(s))+np.diag(.05*(np.max(k[:,i])*sup/s)**2)
        b=np.linalg.solve(G+reg,rhs/s)/s;out.append(b)
    return np.stack(out,1)

def combine(dat,ou,co,alpha):
    F,L,J,gr,sup,_,_=dat;U,R,A,B,en,Sup,LU,Grad=ou
    k=-np.expm1(-ts[:,None]*alpha)/alpha;kp=np.exp(-ts[:,None]*alpha)
    f=F@co;lf=L@co;j=J@co;g=np.einsum('nki,kf->nfi',gr,co)
    # lift low camera gradients to disjoint two extra slots
    G0=np.concatenate([Grad,np.zeros((*Grad.shape[:-1],2))],3)
    ux=U+k[:,None,:]*f[None];lx=LU+k[:,None,:]*lf[None];jx=A+k[:,None,:]*j[None];dt=R+LU+kp[:,None,:]*f[None]
    gx=G0+k[:,None,:,None]*g[None];sx=Sup+k*np.einsum('i,if->f',sup,abs(co))
    return ux,lx,jx,dt,gx,sx

def make(A):
    u,l,j,dt,g,s=A
    raw=np.einsum('t,tnp->np',ws,u[::-1,:,:3]*l[:,:,3,None]-l[::-1,:,:3]*u[:,:,3,None])
    z=u[::-1,:,:3]*l[:,:,3,None]+l[::-1,:,:3]*u[:,:,3,None]+2*np.einsum('tnpi,tni->tnp',g[::-1,:,:3],g[:,:,3])
    return raw,z.transpose(1,2,0)

def audit(A,V,score,beta):
    u,l,ju,dt,g,s=A;v,lv,jv,dv,gv,sv=V;r=dt-l;ru=np.mean(r*r,1)
    raw,ctrl=make(A);base=raw-np.einsum('npd,pd->np',ctrl,beta)
    corr=-np.einsum('t,tnp->np',ws,(v[::-1,:,:3]-u[::-1,:,:3])*r[:,:,3,None]-(v[::-1,:,3,None]-u[::-1,:,3,None])*r[:,:,:3])
    pt=base+corr;av=dv+lv;cr=dv-lv+2*jv;c2=np.mean(cr*cr,1);b2=np.mean(av*av,1);bc=np.mean(av*cr,1);ee=np.mean(np.sum(gv*gv,3),1)
    vals=[]
    for i in range(3):
        j=3;errs=[]
        for mult in (.25,.5,1.,2.,4.):
            lam=mult/T;fr=np.sqrt(np.einsum('t,tf->f',ws*np.exp(2*lam*(T-ts)),ru/lam));allb=[]
            for v0 in np.linspace(0,1,21):
                norm=np.sqrt(np.maximum(0,(v0*v0*c2+(1-v0)**2*b2+2*v0*(1-v0)*bc)/lam));allb.append(norm+2*(1-v0)*np.sqrt(ee)+2*v0*score*sv/np.sqrt(lam))
            du=np.sqrt(np.einsum('t,tf->f',ws*np.exp(-2*lam*ts),np.min(allb,0)**2));errs.append(float(fr[i]*du[j]+fr[j]*du[i]))
        p=float(pt[:,i].mean());se=float(pt[:,i].reshape(N,-1).mean(1).std(ddof=1)/np.sqrt(N));er=min(errs)
        vals.append(dict(point=p,SE=se,error=er,nominal=abs(p)>er,minus2SE=abs(p)>er+2*se))
    return dict(results=vals,forward_rms=np.sqrt(np.einsum('t,tf->f',ws,ru)/T).tolist(),sup_forward=np.max(s,0).tolist(),sup_dual=np.max(sv,0).tolist())

def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];panels=[];ref=json.loads((HERE/f'R{R}_actual_score_reference_refinement.json').read_text())['roots']
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[];ous=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            jold=F0-np.einsum('k,nki->ni',d,grad);h0=jold-act;e0=np.broadcast_to(obj.e0,y.shape);Hbank=np.stack([h0,F0-act,e0,y,y[:,G.i0,None]*e0,y*(G.K>45)],1);j=jold+np.einsum('k,nki->ni',np.array(ref[k]['h_delta']),Hbank);h=j-act;deltaP=np.concatenate([(F0-fd)[:,None],Q[:,-3:]-grad[:,-3:]],1);Sh=np.concatenate([dual_S(G,y,h,pre)[:,None],skew_parts(obj,y,dr,h)],1);r=j-np.einsum('k,nki->ni',np.array(ref[k]['S_weights']),deltaP-Sh)
            rows0.append([[full_basis(G,x,P+act,j,cam,high=hh)for cam in CAM]for hh in (False,True)]);ous.append([evaluate(M,G,y,x,P,act,j,cam,ts)for cam in CAM]);sc.append(np.sum(abs(r)**2,1))
        arr=[[[np.concatenate([q[hh][c][i]for q in rows0])if i<4 else rows0[0][hh][c][i] for i in range(7)]for c in range(2)]for hh in range(2)]
        uo=[[np.concatenate([q[c][i]for q in ous],1)if i!=5 else ous[0][c][i]for i in range(8)]for c in range(2)]
        panels.append((arr,uo,np.sqrt(np.concatenate(sc).mean()),rec['sha256']));print(R,k,'data eval',flush=True)
    out=[]
    for k,(arr,uo,score,sha) in enumerate(panels):
        tr,to,_,_=panels[1-k];res=[]
        for hh in range(2):
            q=[]
            for c,cam in enumerate(CAM):
                a=G.K[[G.idx[p]for p in CAM[cam]]]+G.m[0];alpha=np.r_[2*a,np.dot(abs(CLOSURE[cam]),a)]
                cf=fit_corr(tr[hh][c],to[c],alpha);cr=fit_corr(tr[hh][c],to[c],alpha,True)
                A=combine(arr[hh][c],uo[c],cf,alpha);V=combine(arr[hh][c],uo[c],cr,alpha);train=combine(tr[hh][c],to[c],cf,alpha);beta=fit0(*make(train))
                q.append(dict(forward_coeff=cf.tolist(),reverse_coeff=cr.tolist(),same=audit(A,A,score,beta),dual=audit(A,V,score,beta)))
            res.append(q)
        print(R,k,'B low/full',[[[round(x['error'],7)for x in z[1][choice]['results']]for choice in ('same','dual')]for z in res],flush=True);out.append(dict(root=SEEDS[R][k],sha=sha,score=float(score),results=res))
    (HERE/f'R{R}_actual_noisy_movie_refined_reference.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='actual bounded noisy analytic OU residual correction, held static root; no new physics',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
