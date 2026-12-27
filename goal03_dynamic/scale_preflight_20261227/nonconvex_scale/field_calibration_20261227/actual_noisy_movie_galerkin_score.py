"""Bounded static Galerkin forward and reverse trials, analytic noisy endpoints.
No time-ordered physical acquisition; cross-root fits generator only."""
from actual_movie_noisy_ou_score_defect import *
from scipy.linalg import expm

def low_basis(x,a,cam):
    """Monomial radial and harmonic envelope bank; same exact detector-smoothed initial envelope."""
    den=1+2*QG*NVAR;q=QG/den;z=x[:,0::2]+1j*x[:,1::2];rr=abs(z)**2;ep=np.exp(-rr@q);n=np.asarray(CLOSURE[cam]);k=abs(n);zz=np.where(n>0,z,z.conj())
    closure=np.prod(zz**k,1).real;gcl=np.zeros_like(x)
    for j in range(3):
        w=k[j]*zz[:,j]**(k[j]-1)*np.prod((zz**k)[:,np.arange(3)!=j],1);gcl[:,2*j]=w.real;gcl[:,2*j+1]=(1j*np.sign(n[j])*w).real
    rad=[(0,0,0)]+[tuple(int(i==j)for i in range(3))for j in range(3)]+[tuple(int(i==j)+int(i==l)for i in range(3))for j in range(3)for l in range(j,3)]
    spec=[(False,r)for r in rad]+[(True,r)for r in rad[:4]]
    f=[];g=[];lap=[];sup=[];supf=[]
    for c,r in spec:
        R=np.prod(rr**np.array(r),1);P=R*closure if c else R;gp=np.zeros_like(x);lp=np.zeros((len(x),3));deg=2*np.array(r)+(k if c else 0)
        for j in range(3):
            jmask=np.arange(3)!=j;prod=np.prod(rr[:,jmask]**np.array(r)[jmask],1)
            if r[j]>0:
                p=2*r[j]*rr[:,j]**(r[j]-1)*prod
                gp[:,2*j:2*j+2]=p[:,None]*x[:,2*j:2*j+2]*(closure[:,None]if c else 1)
                lp[:,j]=4*r[j]**2*rr[:,j]**(r[j]-1)*prod*(closure if c else 1)
                if c:lp[:,j]+=4*r[j]*k[j]*rr[:,j]**(r[j]-1)*prod*closure
            if c:gp[:,2*j:2*j+2]+=R[:,None]*gcl[:,2*j:2*j+2]
        G=(gp-2*x*np.repeat(q,2)*P[:,None])*ep[:,None]
        for j in range(3):lp[:,j]=ep*(lp[:,j]-4*q[j]*np.sum(x[:,2*j:2*j+2]*gp[:,2*j:2*j+2],1)+(4*q[j]**2*rr[:,j]-4*q[j])*P)
        sf=float(np.prod([rm(int(deg[j]),q[j])for j in range(3)]));sb=[]
        for j in range(3):
            d=int(deg[j]);v=(d*rm(d-1,q[j]) if d>0 else 0)+2*q[j]*rm(d+1,q[j]);sb.append(v*np.prod([rm(int(deg[l]),q[l])for l in range(3)if l!=j]))
        f.append(P*ep);g.append(G);lap.append(lp@D);sup.append(np.linalg.norm(np.array(sb)/(np.sqrt(2)*S)));supf.append(sf)
    f=np.stack(f,1);g=np.stack(g,1);lap=np.stack(lap,1);sup=np.array(sup);supf=np.array(supf)
    # Exact noisy initial witness decomposition in this bank.
    coef=np.zeros((len(spec),4));pref=np.prod(1/den);h=1/den;mv=NVAR/den
    for i in range(3):
        coef[0,i]=pref*(2*mv[i]-2*D[i]/a[i]-2*NVAR[i]);coef[1+i,i]=pref*h[i]**2
    coef[len(rad),3]=pref*np.prod(h**k)
    return f,g,lap,sup,supf,coef

def full_basis(G,X,B,j,cam,high=True):
    ids=[G.idx[p]for p in CAM[cam]];a=G.K[ids]+G.m[0];x=to_real(X[:,ids]/S);b=to_real(B[:,ids]/S);jt=to_real(j[:,ids]/S)
    F,g,lap,sup,supf,co=low_basis(x,a,cam);L=lap+np.einsum('nfi,ni->nf',g,b);J=np.einsum('nfi,ni->nf',g,jt);gp=g/np.repeat(np.sqrt(2)*S,2);n=len(X)
    # add 2 orthogonal score-gradient slots for zero and high shells.
    e=np.zeros((n,len(sup),2));gr=np.concatenate([gp,e],2)
    if high:
        eps=1e-30
        # multiply exact input endpoints by bounded strictly disjoint zero/high radial features.
        f0=F@co;l0=L@co;j0=J@co;g0=np.einsum('nki,kf->nfi',gp,co)
        s0=ou_pack(x,0.,a,cam)[3];sf0=np.abs(co).T@supf
        masks=[(G.K==0),(G.K>45)];gamma=(.5,.25)
        FF=[];LL=[];JJ=[];GG=[];SS=[]
        for m,(mask,ga) in enumerate(zip(masks,gamma)):
            xx=X[:,mask];rb=np.sum(abs(xx)**2,1);lr=2*np.sum((xx.conj()*B[:,mask]).real,1)+2*mask.sum();jr=2*np.sum((xx.conj()*j[:,mask]).real,1)
            v=np.exp(-ga*rb)
            for k in (0,1):
                fun=v*(rb**k);d=v*((k*rb**(k-1)if k else 0)-ga*rb**k);dd=v*((-2*ga*k*rb**(k-1)if k else 0)+ga*ga*rb**k)
                lh=d*lr+dd*4*rb;ah=d*jr
                FF.append(f0*fun[:,None]);LL.append(l0*fun[:,None]+f0*lh[:,None]);JJ.append(j0*fun[:,None]+f0*ah[:,None])
                vv=np.zeros((n,4,2));vv[:,:,m]=f0*(d*2*np.sqrt(rb))[:,None];GG.append(np.concatenate([g0*fun[:,None,None],vv],2))
                supH=rm(2*k,ga);supD=2*ga*rm(2*k+1,ga)+(2*k*rm(2*k-1,ga)if k else 0)
                SS.append(np.sqrt((s0*supH)**2+(sf0*supD)**2))
        F=np.concatenate([F]+FF,1);L=np.concatenate([L]+LL,1);J=np.concatenate([J]+JJ,1);gr=np.concatenate([gr]+GG,1);sup=np.r_[sup,np.concatenate(SS)];co=np.concatenate([co,np.zeros((len(sup)-len(co),4))],0)
    F=np.c_[F,np.ones(n)];L=np.c_[L,np.zeros(n)];J=np.c_[J,np.zeros(n)];gr=np.concatenate([gr,np.zeros((n,1,8))],1);sup=np.r_[sup,0.];co=np.concatenate([co,np.zeros((1,4))],0)
    initial=F@co;f=ou_pack(x,0.,a,cam)[0];assert np.max(abs(initial-f))<1e-11
    return F,L,J,gr,sup,co,ou_pack(x,0.,a,cam)[3]

def fit_model(data,ridge=1e-4):
    F,L,J,gr,sup,co,s0=data;scale=np.maximum(np.sqrt(np.mean(F*F,0)),1e-12);X=F/scale;Y=L/scale;G=X.T@X/len(X);E=np.einsum('nfi,ngi->fg',gr/scale[None,:,None],gr/scale[None,:,None])/len(X);B=X.T@Y/len(X);K=(B-B.T)/2;K[-1]=0;K[:,-1]=0
    reg=np.eye(len(G))*ridge;reg[-1,-1]=0
    M=np.linalg.solve(G+reg,K-E);M[:,-1]=0;N=np.linalg.solve(G+reg,-K-E);N[:,-1]=0
    # empirical exact surrogate reverse generator fit alternative, stationary dissipative trial version primary.
    U=np.linalg.solve(G+reg,X.T@((L-2*J)/scale)/len(X));U[:,-1]=0
    return M,N,U,scale

def trial(data,model):
    F,L,J,gr,sup,co,s0=data;M,N,U,scale=model
    def evaluate(M):
        coef=np.array([expm(t*M)@(co*scale[:,None]) for t in ts])/scale[None,:,None];cd=np.einsum('ij,tjf->tif',M,coef*scale[None,:,None])/scale[None,:,None]
        f=np.einsum('ni,tif->tnf',F,coef);lf=np.einsum('ni,tif->tnf',L,coef);jt=np.einsum('ni,tif->tnf',J,coef);dt=np.einsum('ni,tif->tnf',F,cd)
        g=np.einsum('nki,tkl->tnli',gr,coef);sup0=np.minimum(np.einsum('i,tif->tf',sup,abs(coef)),s0+np.einsum('i,tif->tf',sup,abs(coef-co[None])))
        return f,lf,jt,dt,g,sup0,coef
    A=evaluate(M);B=evaluate(N);C=evaluate(U)
    return A,B,C

def audit(dat,model,score,beta=None):
    A,B,C=trial(dat,model);fu,lu,ju,du,gu,supu,co=A;r=du-lu;ru=np.mean(r*r,1)
    base=np.einsum('t,tnp->np',ws,fu[::-1,:,:3]*lu[:,:,3,None]-lu[::-1,:,:3]*fu[:,:,3,None]);cv=(fu[::-1,:,:3]*lu[:,:,3,None]+lu[::-1,:,:3]*fu[:,:,3,None]+2*np.einsum('tnpi,tni->tnp',gu[::-1,:,:3],gu[:,:,3])).transpose(1,2,0)
    if beta is None:return base,cv
    base=base-np.einsum('npd,pd->np',cv,beta);out=[]
    for choice,Dv in enumerate((A,B,C)):
        fv,lv,jv,dv,gv,supv,_=Dv;corr=-np.einsum('t,tnp->np',ws,(fv[::-1,:,:3]-fu[::-1,:,:3])*r[:,:,3,None]-(fv[::-1,:,3,None]-fu[::-1,:,3,None])*r[:,:,:3])
        pt=base+corr;av=dv+lv;cr=dv-lv+2*jv;c2=np.mean(cr*cr,1);b2=np.mean(av*av,1);bc=np.mean(av*cr,1);ee=np.mean(np.sum(gv*gv,3),1)
        cases=[]
        for i in range(3):
            j=3;errs=[]
            for mult in (.25,.5,1.,2.,4.):
                lam=mult/T
                fr=np.sqrt(np.einsum('t,tf->f',ws*np.exp(2*lam*(T-ts)),ru/lam))
                allb=[]
                for v in np.linspace(0,1,11):
                    norm=np.sqrt(np.maximum(0,(v*v*c2+(1-v)**2*b2+2*v*(1-v)*bc)/lam));allb.append(norm+2*(1-v)*np.sqrt(ee)+2*v*score*supv/np.sqrt(lam))
                dual=np.sqrt(np.einsum('t,tf->f',ws*np.exp(-2*lam*ts),np.min(allb,0)**2));errs.append(float(fr[i]*dual[j]+fr[j]*dual[i]))
            p=float(pt[:,i].mean());se=float(pt[:,i].reshape(N,-1).mean(1).std(ddof=1)/np.sqrt(N));er=min(errs)
            cases.append(dict(point=p,SE=se,error=er,nominal=abs(p)>er,minus2SE=abs(p)>er+2*se))
        out.append(cases)
    return dict(choices=out,forward_rms=np.sqrt(np.einsum('t,tf->f',ws,ru)/T).tolist(),sup_forward=np.max(supu,0).tolist(),sup_dual=[np.max(q[5],0).tolist()for q in (A,B,C)])

def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];panels=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            j=F0-np.einsum('k,nki->ni',d,grad);h=j-act;qd=fd-np.einsum('k,nki->ni',d,Q);r=qd+dual_S(G,y,h,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,h))
            rows0.append([[full_basis(G,x,P+act,j,cam,high=hh)for cam in CAM]for hh in (False,True)]);sc.append(np.sum(abs(r)**2,1))
        arr=[[[np.concatenate([q[hh][c][i]for q in rows0])if i<4 else rows0[0][hh][c][i] for i in range(7)]for c in range(2)]for hh in range(2)]
        panels.append((arr,np.sqrt(np.concatenate(sc).mean()),rec['sha256']));print(R,k,'data evaluated',flush=True)
    out=[]
    for k,(arr,score,sha) in enumerate(panels):
        tr=panels[1-k][0];res=[]
        for hh in range(2):
            q=[]
            for c in range(2):
                model=fit_model(tr[hh][c]);beta=fit0(*audit(tr[hh][c],model,score));q.append(audit(arr[hh][c],model,score,beta))
            res.append(q)
        print(R,k,'B low/full',[[[round(x['error'],7)for x in dd]for dd in z[1]['choices']]for z in res],flush=True);out.append(dict(root=SEEDS[R][k],sha=sha,score=float(score),results=res))
    (HERE/f'R{R}_actual_noisy_movie_galerkin_score.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='bounded exact noisy initial Galerkin on other approved old static root, generator fit only; nonstrict propagation and witness diagnostics',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
