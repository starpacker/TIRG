"""True finite-drive fixed .004-gap CAMERA bounded witnesses, exact OU trial and score-defect dual.
Uses only existing unordered static full-field records, no physical trajectories or confirmation."""
from actual_full_field_bidual_product import *
from numpy.polynomial.legendre import leggauss
from static_drift_moment_diagnostic import NOISE
T=.004;QG=.2;NVAR=np.array([NOISE[k] for k in (9,18,45)])/(2*S*S)
xg,wg=leggauss(24);ts=T*(xg+1)/2;ws=T*wg/2
def rm(k,g):return 1. if k==0 else (k/(2*g*np.e))**(k/2)

def ou_pack(x,t,a,cam):
    # Normalized camera coordinates x = (Re X/S, Im X/S), D=1/(2S²).
    # Exact OU on P(x) exp(-QG|x|²), Gaussian tilted mean/cov.
    a=np.asarray(a);v=D/a*(-np.expm1(-2*a*t))+NVAR;den=1+2*QG*v;h=np.exp(-a*t)/den;mvar=v/den;q=QG*np.exp(-2*a*t)/den;c=np.prod(den**-1)
    z=x[:,0::2]+1j*x[:,1::2];rr=abs(z)**2;ex=c*np.exp(-rr@q)
    n=np.asarray(CLOSURE[cam]);k=abs(n);hp=np.prod(h**k);zz=np.where(n>0,z,z.conj());vv=zz**k
    f=[];g=[];lap=[];sup=[]
    for i in range(4):
        P=np.empty(len(x));dp=np.zeros_like(x);lp=np.zeros((len(x),3));uu=np.zeros(3)
        if i<3:
            c0=2*mvar[i]-2*D[i]/a[i]-2*NVAR[i];P=h[i]**2*rr[:,i]+c0;dp[:,2*i:2*i+2]=2*h[i]**2*x[:,2*i:2*i+2];lp[:,i]=4*h[i]**2
            for j in range(3):
                if j==i:uu[j]=2*(h[i]**2+q[i]*abs(c0))*rm(1,q[i])+2*q[i]*h[i]**2*rm(3,q[i])
                else:uu[j]=2*q[j]*rm(1,q[j])*(h[i]**2*rm(2,q[i])+abs(c0))
        else:
            P=hp*np.prod(vv,1).real
            for j in range(3):
                dg=hp*k[j]*zz[:,j]**(k[j]-1)*np.prod(vv[:,np.arange(3)!=j],1)
                dp[:,2*j]=dg.real;dp[:,2*j+1]=(1j*np.sign(n[j])*dg).real
                uu[j]=(k[j]*rm(int(k[j]-1),q[j])+2*q[j]*rm(int(k[j]+1),q[j]))*hp*np.prod([rm(int(k[l]),q[l])for l in range(3)if l!=j])
        grad=(dp-2*np.repeat(q,2)*x*P[:,None])*ex[:,None]
        for j in range(3):
            lp[:,j]=ex*(lp[:,j]-4*q[j]*np.sum(x[:,2*j:2*j+2]*dp[:,2*j:2*j+2],1)+(4*q[j]**2*rr[:,j]-4*q[j])*P)
        f.append(ex*P);g.append(grad);lap.append(lp@D);sup.append(c*np.linalg.norm(uu/np.sqrt(2)/S))
    return np.stack(f,1),np.stack(g,1),np.stack(lap,1),np.array(sup)

def check():
    z=np.arange(30).reshape(5,6)*.04-.5;a=np.array([17.,26.,53.]);eps=1e-7
    errs=[]
    for cam in CAM:
        for t in (0.,.001,.0035):
            f,g,lap,sup=ou_pack(z,t,a,cam)
            fd=(ou_pack(z,t+eps,a,cam)[0]-ou_pack(z,t-eps,a,cam)[0])/(2*eps)
            L0=lap-np.einsum('nfi,ni->nf',g,z*np.repeat(a,2))
            err=np.max(abs(fd-L0));assert err<1e-5,err;errs.append(float(err))
            # deterministic finite-difference gradients.
            for j in range(6):
                Z=z.copy();Z[:,j]+=eps;Y=z.copy();Y[:,j]-=eps
                F=(ou_pack(Z,t,a,cam)[0]-ou_pack(Y,t,a,cam)[0])/(2*eps)
                assert np.max(abs(F-g[:,:,j]))<1e-7
            assert np.all(np.sqrt(np.sum((g/np.repeat(np.sqrt(2)*S,2))**2,2))<=sup[None]+1e-10)
    print('OU exact time-PDE deterministic FD max',max(errs),flush=True)

def evaluate(M,G,Y,X,P,act,j,cam,times):
    ids=[G.idx[p]for p in CAM[cam]];a=G.K[ids]+G.m[0];x=to_real(X[:,ids]/S);b=to_real((P+act)[:,ids]/S);jt=to_real(j[:,ids]/S);db=b+x*np.repeat(a,2)
    U=[];R=[];A=[];B=[];en=[];Sup=[];L=[];Grad=[]
    for t in times:
        f,g,lap,sup=ou_pack(x,t,a,cam);L0=lap-np.einsum('nfi,ni->nf',g,x*np.repeat(a,2));r=-np.einsum('nfi,ni->nf',g,db);J=np.einsum('nfi,ni->nf',g,jt);av=2*L0-r
        L.append(L0-r);U.append(f);R.append(r);A.append(J);B.append(av);Gg=g/np.repeat(np.sqrt(2)*S,2);Grad.append(Gg);en.append(np.sum(Gg**2,2));Sup.append(sup)
    return [np.stack(u)for u in (U,R,A,B,en,Sup,L,Grad)]
def fit0(raw,ctrl):
    out=[]
    for k in range(3):
        X=ctrl[:,k];y=raw[:,k];X=X-X.mean(0);y=y-y.mean();s=np.maximum(np.sqrt(np.mean(X*X,0)),1e-20);Z=X/s
        out.append(np.linalg.solve(Z.T@Z+1e-3*len(Z)*np.eye(len(s)),Z.T@y)/s)
    return np.stack(out)
def make_trial(data):
    U,R,A,B,en,Sup,L,Grad=data
    # time nodes symmetric on [0,t], trial skew; exact stationary controls from L(product).
    f=U[::-1,:,:3];c=U[:,:,3,None];fl=L[::-1,:,:3];cl=L[:,:,3,None]
    raw=np.einsum('t,tnp->np',ws,f*cl-fl*c)
    z=f*cl+fl*c+2*np.einsum('tnpi,tni->tnp',Grad[::-1,:,:3],Grad[:,:,3])
    ctrl=z.transpose(1,2,0)
    return raw,ctrl

def audit(data,score,beta,fourth):
    U,R,A,B,en,Sup,L,Grad=data
    raw,ctrl=make_trial(data);m=raw-np.einsum('npd,pd->np',ctrl,beta)
    # explicit surrogate adjoint residual = r+2j_t·∇u. True one includes -2a·∇u, bounded via score-defect.
    C=R+2*A;r2=np.mean(R*R,1);c2=np.mean(C*C,1);b2=np.mean(B*B,1);bc=np.mean(B*C,1);ee=en.mean(1)
    # Sup is deterministic bound, identical across sample batches.
    sf=Sup
    result=[]
    for i in range(3):
        j=3;rr=[]
        for mult in (.125,.25,.5,1.,2.,4.):
            lam=mult/T
            fv=np.sqrt(np.einsum('t,tf->f',ws*np.exp(2*lam*(T-ts)),r2/lam))
            # two-sided dual error in energy dual norm. Blend exact semilinear identities/triangle.
            old=np.sqrt(b2/lam)+2*np.sqrt(ee)
            sc=np.sqrt(c2/lam)+2*score*sf/np.sqrt(lam)
            allb=[]
            for v in np.linspace(0,1,21):
                norm=np.sqrt(np.maximum(0,(v*v*c2+(1-v)**2*b2+2*v*(1-v)*bc)/lam))
                allb.append(norm+2*(1-v)*np.sqrt(ee)+2*v*score*sf/np.sqrt(lam))
            new=np.min(allb,0)
            Dold=np.sqrt(np.einsum('t,tf->f',ws*np.exp(-2*lam*ts),old**2));Dnew=np.sqrt(np.einsum('t,tf->f',ws*np.exp(-2*lam*ts),new**2))
            Dsc=np.sqrt(np.einsum('t,tf->f',ws*np.exp(-2*lam*ts),sc**2))
            rr.append([mult,float(fv[i]*Dold[j]+fv[j]*Dold[i]),float(fv[i]*Dnew[j]+fv[j]*Dnew[i]),float(fv[i]*Dsc[j]+fv[j]*Dsc[i])])
        old=min(q[1]for q in rr);new=min(q[2]for q in rr);sc=min(q[3]for q in rr);point=float(m[:,i].mean())
        se=float(m[:,i].reshape(N,-1).mean(1).std(ddof=1)/np.sqrt(N));den=4*np.sqrt(fourth[i]*fourth[3]);result.append(dict(point=point,chain_SE=se,raw=float(raw[:,i].mean()),old=old,new=new,score_only=sc,ratio=new/old,nominal_sign=abs(point)>new,nominal_KL_lower=max(abs(point)-new,0)**2/den,sensitivity_KL_lower_minus2SE=max(abs(point)-new-2*se,0)**2/den,candidates=rr,variance_ratio=float(raw[:,i].var()/max(m[:,i].var(),1e-50))))
    return result

from static_finite_gap_noise_moments import cmom
from math import comb
def noisy_fourth(M,X,cam,a):
    ids=[M.idx[p]for p in CAM[cam]];z=X[:,ids]/S
    den=1+8*QG*NVAR;h=1/den;mvar=NVAR/den;qs=4*QG/den;pref=np.prod(1/den)*np.exp(-abs(z)**2@qs)
    zz=z*h;v=2*mvar;mn=2*NVAR+2*D/a
    rv=sum(comb(4,k)*(-mn)**(4-k)*cmom(zz,k,k,v)for k in range(5)).real
    n=CLOSURE[cam];w=np.where(n>0,zz,zz.conj());k=abs(n)
    cv=sum(comb(4,j)*np.prod(np.stack([cmom(w[:,i],int(k[i]*j),int(k[i]*(4-j)),v[i])for i in range(3)],1),1)for j in range(5)).real/16
    return pref[:,None]*np.c_[rv,cv]
def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];panels=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[];fm=[]
        for c in range(N):
            X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
            for i in range(0,len(X),6):
                x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
                fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
                j=F0-np.einsum('k,nki->ni',d,grad);h=j-act;qd=fd-np.einsum('k,nki->ni',d,Q);rr=qd+dual_S(G,y,h,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,h))
                fm.append(np.stack([noisy_fourth(M,x,cam,G.K[[G.idx[p]for p in CAM[cam]]]+G.m[0])for cam in CAM],1));sc.append(np.sum(abs(rr)**2,1));rows0.append([evaluate(M,G,y,x,P,act,j,cam,ts)for cam in CAM])
        # all 8 arrays except deterministic sup (index5) concatenate along sample axis.
        arr=[[np.concatenate([q[c][i]for q in rows0],axis=1) if i!=5 else rows0[0][c][i] for i in range(8)]for c in range(2)]
        score=float(np.sqrt(np.concatenate(sc).mean()));panels.append((arr,score,rec['sha256'],len(np.concatenate(sc)),np.concatenate(fm).mean(0)))
        print(R,k,'data eval score',score,flush=True)
    out=[]
    for k,(arr,score,sha,n,fourth) in enumerate(panels):
        trial=panels[1-k][0];res=[audit(arr[c],score,fit0(*make_trial(trial[c])),fourth[c])for c in range(2)]
        print(R,k,'B',res[1],flush=True);out.append(dict(root=SEEDS[R][k],raw_sha256=sha,samples=n,score_residual=score,observed_fourth=fourth.tolist(),results=res))
    (HERE/f'R{R}_actual_movie_noisy_ou_score_defect.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='actual detector noisy bounded two-frame witness analytic conditional Gaussian moment and OU propagation; exact residual product, old static plug-in only, no physical acquisition or strict movie KL',roots=out),indent=2)+'\n')
if __name__=='__main__':
    check();main(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 4)
