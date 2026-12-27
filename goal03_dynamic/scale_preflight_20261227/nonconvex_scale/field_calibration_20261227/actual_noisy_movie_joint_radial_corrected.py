"""Combined, pre-fixed zero-sum radial contrast (-1/2,-1/2,1) vs closure.
Not a new physical experiment, confirmation or changed acceptance; old approved static data."""
from actual_noisy_movie_joint_refined import *
from math import factorial
from actual_noisy_movie_current_gauge import params
ALPHA=np.array([-.5,-.5,1.])
def joint_bank(G,Y,X,P,act,j,cam,dat,alpha=ALPHA):
    ids=[G.idx[p]for p in CAM[cam]];a=tuple(map(float,G.K[ids]+G.m[0]));x=to_real(X[:,ids]/S);xx=np.sqrt(2)*to_real(X[:,ids]);n=np.asarray(CLOSURE[cam]);k=abs(n);sc=np.repeat(np.sqrt(2)*S,2)
    db=np.sqrt(2)*to_real((P[:,ids]+act[:,ids]+Y[:,ids]*np.array(a)));jt=np.sqrt(2)*to_real(j[:,ids]);Q,_,Jrow,_=rows(G,Y,cam,0.);Jlow=Jrow@Q.T
    z=x[:,0::2]+1j*x[:,1::2];rr=abs(z)**2;zz=np.where(n>0,z,z.conj());vv=zz**k;c=np.prod(vv,1).real
    gc=np.zeros_like(x);grr=np.zeros((len(x),3,6))
    for l in range(3):
        v=k[l]*zz[:,l]**(k[l]-1)*np.prod(vv[:,np.arange(3)!=l],1);gc[:,2*l]=v.real;gc[:,2*l+1]=(1j*np.sign(n[l])*v).real;grr[:,l,2*l:2*l+2]=2*x[:,2*l:2*l+2]/sc[2*l:2*l+2]
    gc/=sc;omega=np.dot(k,a);U,R,A,B,en,Sup,L,Grad=dat
    W=np.einsum('t,tnpi,p->ni',ws,U[::-1,:,:3,None]*Grad[:,:,3,None,:]-U[:,:,3,None,None]*Grad[::-1,:,:3],alpha)
    cand=[];curl=[];rad=[np.ones(len(x))]+[rr[:,j]for j in range(3)];rg=[np.zeros_like(x)]+[grr[:,j]for j in range(3)]
    for i,(fun,er) in enumerate(primal_gauge(cam,a)):
        v=np.stack([np.broadcast_to(q,(len(x),))for q in fun(*xx.T)],1);S0=v[:,:36].reshape(len(x),6,6);fr=rr[:,i];gr=grr[:,i];W0=fr[:,None]*gc-c[:,None]*gr
        al=(omega-2*a[i])/(omega+2*a[i]);be=4*D[i]*(1+al*(1+k[i]))/omega;gp=al*(fr[:,None]*gc+c[:,None]*gr)+be*gc
        D0=W0-gp+np.einsum('nij,nj->ni',S0,db);cj=-np.einsum('nij,nij->n',S0,Jlow)
        for qe in (.1,.25,.5):
            e=T*np.exp(-qe*rr.sum(1));ge=-2*qe*x*e[:,None]/sc
            for v0,g0 in zip(rad,rg):
                mult=e*v0;gm=ge*v0[:,None]+e[:,None]*g0
                cand.append(mult[:,None]*D0+np.einsum('nij,nj->ni',S0,gm));curl.append(mult*cj)
    for qe in (.1,.25,.5):
        e=T*np.exp(-qe*rr.sum(1));ge=-2*qe*x*e[:,None]/sc
        rad2=rad+[rr[:,j]**2 for j in range(3)];rg2=rg+[2*rr[:,j,None]*grr[:,j]for j in range(3)]
        for v0,g0 in zip(rad2,rg2):
            mult=e*v0;gm=ge*v0[:,None]+e[:,None]*g0;cand.append(mult[:,None]*gc+c[:,None]*gm);curl.append(np.zeros(len(x)))
    V=np.stack([W]+cand,1);C=V@V.transpose(0,2,1);J=np.einsum('nki,ni->nk',V,jt)
    return C,np.stack([np.zeros(len(x))]+curl,1),J
def combined_fsup(a,alpha=ALPHA):
    cen=2*D/a+2*NVAR
    return max(abs(alpha))*rm(2,QG)+abs(alpha@cen)
def combined_gsup(s,a,alpha=ALPHA):
    h,mvar,q,pref=params(s,a);A=alpha*h**2;C=alpha@(2*mvar-2*D/a-2*NVAR);v=[]
    for j in range(3):
        x=2*(abs(A[j]-q[j]*C)*rm(1,q[j])+q[j]*abs(A[j])*rm(3,q[j])+q[j]*rm(1,q[j])*sum(abs(A[l])*rm(2,q[l])for l in range(3)if l!=j));v.append(x)
    return pref*np.linalg.norm(np.array(v)/(np.sqrt(2)*S))
def tail_combo(G,x,P,act,j,cam,co=None,alpha=ALPHA):
    ids=[G.idx[p]for p in CAM[cam]];a=G.K[ids]+G.m[0];rate=np.r_[2*a,np.dot(abs(CLOSURE[cam]),a)];z=to_real(x[:,ids]/S);b=to_real((P+act)[:,ids]/S);db=b+z*np.repeat(a,2);jt=to_real(j[:,ids]/S)
    dat=full_basis(G,x,P+act,j,cam,False);F,L,J,gr,sup,_,_=dat
    if co is None:co=np.zeros((F.shape[1],4))
    f=F@co;lf=L@co;jf=J@co;gf=np.einsum('nki,kf->nfi',gr,co);sf=np.einsum('i,if->f',sup,abs(co));fsup=np.r_[low_basis(z,a,cam)[4],1.]@abs(co)
    cmb=np.zeros((4,2));cmb[:3,0]=alpha;cmb[3,1]=1
    C=[];Gr=[];Sup=[];Inner=[];bound=[]
    for s in tt:
        k=-np.expm1(-s*rate)/rate;kp=np.exp(-s*rate);u,g,lap,s0=ou_pack(z,s,a,cam);r=-np.einsum('nfi,ni->nf',g,db);a0=np.einsum('nfi,ni->nf',g,jt)
        rc=r+2*a0+kp[None]*f-k[None]*lf+2*k[None]*jf
        G0=np.concatenate([g/np.repeat(np.sqrt(2)*S,2),np.zeros((len(x),4,2))],2);gg=G0+k[None,:,None]*gf
        C.append((rc@cmb)**2);Gr.append(np.sum(np.einsum('nfi,fj->nji',gg,cmb)**2,2))
        Sup.append(np.r_[combined_gsup(s,a,alpha),s0[3]]+(k*sf)@abs(cmb))
        hh=T-s;kh=-np.expm1(-hh*rate)/rate;bound.append(2*np.r_[combined_fsup(a,alpha),f_bound(a,cam)[3]]+(kh*fsup)@abs(cmb))
        inn=[]
        for t in hh*(tq+1)/2:
            p=-np.expm1(-t*rate)/rate;pp=np.exp(-t*rate);g0=ou_pack(z,t,a,cam)[1];r0=-np.einsum('nfi,ni->nf',g0,db);inn.append(((r0+pp[None]*f-p[None]*lf)@cmb)**2)
        Inner.append(np.stack(inn))
    return tuple(np.stack(v)for v in (C,Gr,Inner,Sup,bound))
def tail_combo_audit(dat,score):
    rc,grad,inner,sup,fb=dat;C=np.sqrt(rc.mean(1));R=np.sqrt(inner.mean(2));E2=np.einsum('k,tkf,t->tf',tw,R,(T-tt)/2);prices=[]
    for f,c in ((0,1),(1,0)):
        e2=E2[:,f];cinf=fb[:,f];g2=grad[:,:,c];caps=[]
        for frac in np.linspace(0,1,81):
            kap=sup[:,c]*frac;tail=np.maximum(g2-kap[:,None]**2,0).mean(1);caps.append(kap**2*e2**2+cinf**2*tail)
        cap=np.sqrt(np.maximum(0,np.min(caps,0)));scalar=float(np.dot(ww,e2*C[:,c]));old=float(2*score*np.dot(ww,e2*sup[:,c]));tail=float(2*score*np.dot(ww,cap));prices.append((scalar,old,tail))
    return dict(prices=prices,tail=float(sum(z[0]+z[2]for z in prices)),sup=float(sum(z[0]+z[1]for z in prices)))
def fourth_combo(M,X,cam,a):
    ids=[M.idx[p]for p in CAM[cam]];z=X[:,ids]/S;den=1+8*QG*NVAR;h=1/den;mvar=NVAR/den;qs=4*QG/den;pref=np.prod(1/den)*np.exp(-(abs(z)**2)@qs);zz=z*h;v=2*mvar;mn=2*NVAR+2*D/a
    moment=np.stack([sum(comb(l,j)*(-mn)**(l-j)*cmom(zz,j,j,v)for j in range(l+1)).real for l in range(5)],2)
    f4=np.zeros(len(X))
    for i in range(5):
      for j in range(5-i):
        k=4-i-j
        f4+=factorial(4)/factorial(i)/factorial(j)/factorial(k)*np.prod(ALPHA**[i,j,k])*moment[:,0,i]*moment[:,1,j]*moment[:,2,k]
    return np.c_[pref*f4,noisy_fourth(M,X,cam,a)[:,3]]
def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];refs=json.loads((HERE/f'R{R}_actual_score_reference_refinement.json').read_text())['roots'];cfdata=json.loads((HERE/f'R{R}_actual_noisy_movie_refined_reference.json').read_text())['roots'];panels=[];trainfields=[]
    # B only fixed witness; A untouched; cannot infer I_A<I_B without actual paired upper.
    cam="B";a=G.K[[G.idx[p]for p in CAM[cam]]]+G.m[0];rate=np.r_[2*a,np.dot(abs(CLOSURE[cam]),a)]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[];tails=[];fm=[];fields=[];cf=np.array(cfdata[k]['results'][0][1]['forward_coeff'])
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0
            j,h,r=refined_j(G,obj,y,P,act,pre,d,refs[k]);ou=evaluate(M,G,y,x,P,act,j,cam,ts);da=full_basis(G,x,P+act,j,cam,False);u,l,jt,dt,g,s=combine(da,ou,cf,rate);dat=(u,dt-l,jt,dt+l,np.sum(g*g,3),s,l,g[:,:,:,:6]);rows0.append(joint_bank(G,y,x,P,act,j,cam,dat));tails.append(tail_combo(G,x,P,act,j,cam,cf));fm.append(fourth_combo(M,x,cam,a));sc.append(r);fields.append((x,y,P,act,j))
        g=[np.concatenate([q[i]for q in rows0])for i in range(3)];t=[np.concatenate([q[i]for q in tails],axis=(2 if i==2 else 1))if i<3 else tails[0][i]for i in range(5)]
        panels.append((g,t,float(np.sqrt(np.concatenate(sc).mean())),np.concatenate(fm).mean(0),rec['sha256']));trainfields.append(fields);print(R,k,'data done',flush=True)
    cross=[]
    for k in range(2):
        cf=np.array(cfdata[k]['results'][0][1]['forward_coeff']);Cs=[]
        for (x,y,P,act,j) in trainfields[1-k]:
            ou=evaluate(M,G,y,x,P,act,j,cam,ts);da=full_basis(G,x,P+act,j,cam,False);u,l,jt,dt,g,s=combine(da,ou,cf,rate);dat=(u,dt-l,jt,dt+l,np.sum(g*g,3),s,l,g[:,:,:,:6]);Cs.append(joint_bank(G,y,x,P,act,j,cam,dat)[0])
        cross.append(np.concatenate(Cs).mean(0));print(R,k,'cross same trial',flush=True)
    out=[]
    for k,((C,S,J),t,score,fm,sha) in enumerate(panels):
        Ct=cross[k];b=fit(Ct);coef=np.r_[1.,-b];q2=np.maximum(0,np.einsum('k,nkl,l->n',coef,C,coef));curr=S[:,1:]@b+J@coef
        p=float(curr.mean());se=float(curr.reshape(N,-1).mean(1).std(ddof=1)/np.sqrt(N));err=float(score*np.sqrt(q2.mean()));tail=tail_combo_audit(t,score);total=err+tail['tail'];den=4*np.sqrt(fm[0]*fm[1]);d0=dict(root=SEEDS[R][k],sha=sha,score=score,alpha=ALPHA.tolist(),point=p,SE=se,current_error=err,propagation=tail,nominal=abs(p)>total,lower=float(max(abs(p)-total,0)**2/den),minus2SE=float(max(abs(p)-total-2*se,0)**2/den),fourth=fm.tolist())
        print(R,k,d0,flush=True);out.append(d0)
    (HERE/f'R{R}_actual_noisy_movie_joint_radial_corrected.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='fixed zero-sum joint radial contrast vs closure with actual noisy bounded OU correction, refined score, independent current gauge, static nominal only, no new acquisition',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
