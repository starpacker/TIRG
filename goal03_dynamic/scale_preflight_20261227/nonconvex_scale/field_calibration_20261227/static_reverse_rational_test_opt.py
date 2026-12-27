"""Actual inverse-energy negative term: rational bounded tests and multi-test variational pricing.
No new physical data; fixed camera and .004 gap, prior static aggregates only."""
from static_signed_paired_defect_price import *
from functools import lru_cache
GAM=(.015,.03,.07,.15,.3,.6,1.2,2.4)
@lru_cache(None)
def functions(cam):
    x=sy.symbols('x:6',real=True);z=[x[2*i]+sy.I*x[2*i+1]for i in range(3)];r=[x[2*i]**2+x[2*i+1]**2 for i in range(3)]
    n=CLOSURE[cam];k=abs(n);g=sy.expand(sy.re(sy.prod((z[i] if n[i]>0 else sy.conjugate(z[i]))**int(k[i])for i in range(3))))
    out=[]
    for i in range(4):
        funcs=[]
        for ga in GAM:
            f=r[i]/(1+ga*r[i])if i<3 else g*sy.prod((1+ga*r[j])**(-sy.Rational(int(k[j]),2))for j in range(3))
            grad=[sy.diff(f,v)for v in x]
            lap=sum(float(D[j//2])*sy.diff(f,v,2)for j,v in enumerate(x))
            funcs.append(sy.lambdify(x,grad+[lap],modules='numpy',cse=True))
        out.append(funcs)
    return out
def sup_rational(cam):
    n=abs(CLOSURE[cam]);out=[]
    for i in range(4):
        ss=[]
        for g in GAM:
            if i<3:s=np.sqrt(D[i])*9/(8*np.sqrt(3*g))
            else:
                val=0
                for j,k in enumerate(n):
                    coef=k*np.sqrt((k-1)**(k-1)/k**k)*g**(-(n.sum()-1)/2)
                    val+=D[j]*coef**2
                s=np.sqrt(val)
            ss.append(s)
        out.append(ss)
    return np.array(out)
def moments(M,X,B,cam):
    d,g,cuts=eval_shell_gap(M,X,B,cam,return_samples=True);x=to_real(X[:,[M.idx[p]for p in CAM[cam]]]/S);b=to_real(B[:,[M.idx[p]for p in CAM[cam]]]/S);Z,_=full_gradient(M,X,cam)
    out=[]
    for i,fl in enumerate(functions(cam)):
        Lw=[];G=[]
        for fun in fl:
            y=np.stack([np.broadcast_to(v,(len(X),))for v in fun(*x.T)],axis=1)
            Lw.append(np.sum(y[:,:6]*b,axis=1)+y[:,6]);G.append(y[:,:6]@Z)
        qw=np.stack(Lw,axis=1);qg=np.stack(G,axis=1)
        ML=qw.T@qw/len(X);ME=np.einsum('nik,njk->ij',qg,qg)/len(X);MC=np.einsum('nik,njk->ij',g[:,i],qg)/len(X)
        out.append((ML,ME,MC))
    return tuple(np.stack([r[j]for r in out])for j in range(3))
def lower_candidates(z0,rr,ML,ME,MC,sup,Jup,lam):
    # candidate w coefficient optimization with actual variational lower evaluated exactly.
    h=z0@MC;cur=Jup*sup
    hu=np.sqrt(np.maximum(0,np.diag(ML)))+cur
    y=np.maximum(0,np.abs(h)-rr*hu)
    single=np.max(y*y/(lam*np.diag(ME)+hu*hu))
    # Reweighted l1 gradient supremum surrogate, optimizing direction only.
    s=np.sqrt(np.maximum(1e-30,lam*np.diag(ME)+np.diag(ML)+cur*cur));M0=lam*ME+2*ML
    zz=h/s;M0=M0/s[:,None]/s[None,:];cur2=cur/s
    beta=zz/(np.diag(M0)+2*cur2**2+1e-12)
    best=single
    for k in range(5):
        p=np.abs(beta*cur2)+1e-10;p/=p.sum()
        beta=np.linalg.solve(M0+np.diag(2*cur2**2/p)+1e-7*np.eye(len(s)),zz)
        c=beta/s
        den=np.sqrt(max(0,c@ML@c))+np.dot(np.abs(c),cur)
        num=max(0,abs(h@c)-rr*den)
        v=num*num/max(1e-30,lam*(c@ME@c)+den*den)
        best=max(best,v)
    return best
def audit(C,E,Z,Old,rates,mat,Jup,points,t=.004):
    n=C.shape[-1]//2;q,w=leggauss(24);s=t*(q+1)/2;w=w*t/2;out=[]
    for cam in range(2):
        D0=mat[cam,0];M=np.array([C[cam,i,i]for i in range(4)])
        ML,ME,MC=[x[cam]for x in Z];sup=sup_rational(list(CAM)[cam])
        oldsup=sup_grad(list(CAM)[cam],rates[cam]);Hup=np.sqrt(Old[cam,:,:,0])+Jup*oldsup;Ew=Old[cam,:,:,1];cross=Old[cam,:,:,2:]
        def timed(nodes,lam):
            v=np.array([[expm(z*m)[:,0]for m in D0]for z in nodes]);vd=np.einsum('fij,tfj->tfi',D0,v)
            R=np.concatenate([vd,-v],axis=2);L=np.concatenate([np.zeros_like(v),v],axis=2)
            r=np.maximum(0,np.einsum('tfi,fij,tfj->tf',R,M,R));l=np.maximum(0,np.einsum('tfi,fij,tfj->tf',L,M,L));en=np.maximum(0,np.einsum('tfi,fij,tfj->tf',v,E[cam],v));z0=vd-lam*v
            num=np.maximum(0,abs(np.einsum('tfi,fgi->tfg',z0,cross))-np.sqrt(r[:,:,None])*Hup[None,:,:])
            old=(num*num/(lam*Ew[None,:,:]+Hup[None,:,:]**2)).max(2)
            alt=np.zeros_like(old)
            for it in range(len(nodes)):
                for i in range(4):alt[it,i]=lower_candidates(z0[it,i],np.sqrt(r[it,i]),ML[i],ME[i],MC[i],sup[i],Jup,lam)
            neg=np.maximum(old,alt);A0=np.maximum(0,l/lam+en-old/lam);A=np.maximum(0,l/lam+en-neg/lam)
            return np.sqrt(r),A0,A
        allcand=[[]for _ in range(3)]
        for m in (.25,.5,1.,2.,4.):
            lam=m/t;rb,_,_=timed(s,lam);quad=np.zeros(3);curr=np.zeros((2,3))
            for b,wb,r0 in zip(s,w,rb):
                u=t-b;ua=u*(q+1)/2;wa=w/t*u;ra,A0,A=timed(ua,lam)
                for i in range(3):
                    j=3;quad[i]+=2*wb*np.dot(wa,ra[:,i])*r0[j]
                    for k,aa in enumerate((A0,A)):
                        af=np.sqrt(np.dot(wa*np.exp(2*lam*(u-ua)),aa[:,i]));ag=np.sqrt(np.dot(wa*np.exp(2*lam*(u-ua)),aa[:,j]))
                        curr[k,i]+=np.sqrt(2)*wb*(af*r0[j]+ag*r0[i])
            for i in range(3):allcand[i].append([m,float(quad[i]+curr[0,i]),float(quad[i]+curr[1,i])])
        aout=[]
        for i in range(3):
            old=min(q[1]for q in allcand[i]);nw=min(q[2]for q in allcand[i]);aout.append(dict(point=float(points[cam,i]),old=old,new=nw,nominal_separate=bool(abs(points[cam,i])>nw),candidates=allcand[i]))
        out.append(aout)
    return out
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()]
    Mo=np.load(HERE/f'R{R}_static_finite_gap_shell_moments.npz');C,E=Mo['C'],Mo['E']
    old=json.loads((HERE/f'R{R}_static_reverse_negative_price.json').read_text())['roots'];bil=json.loads((HERE/f'R{R}_static_finite_gap_bilinear_control.json').read_text())['roots'];roots=[];pins=[]
    for held,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots']
        mat=fit(C[1-held,1].mean(0),E[1-held,1].mean(0),rates);rows=[]
        # fine only, all prior approved snapshots; no protocol or data change.
        for c in range(N):
            X=snap[1,:,c,:]
            for k in range(0,len(X),10):
                Y=X[k:k+10];B=drift(M,Y)
                oo=[moments(M,Y,B,cam)for cam in CAM];rows.append([np.stack([o[j]for o in oo])for j in range(3)])
        Z=[np.mean([r[i]for r in rows],axis=0)for i in range(3)]
        v=old[held][1];point=np.array(bil[held]['coarse_fine'][1]['mean'])[...,2]
        out=audit(C[held,1].mean(0),E[held,1].mean(0),Z,np.array(v['w_moments']),rates,mat,np.sqrt(v['current_sq_nominal']),point)
        roots.append(dict(held=held,results=out,rational_test_moments=[q.tolist()for q in Z]))
        print(R,held,'B old/new/point',[(q['old'],q['new'],q['point'])for q in out[1]],flush=True)
    (HERE/f'R{R}_static_reverse_rational_test_opt.json').write_text(json.dumps(dict(R=R,scope='rational bounded multi-w negative term; old static root plug-in only; exact .004 fixed gap',raw_sha256=pins,roots=roots),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
