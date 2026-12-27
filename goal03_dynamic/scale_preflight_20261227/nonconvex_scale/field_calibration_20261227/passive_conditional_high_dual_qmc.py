"""Conditional high-only exact Poisson residual structure, numerical Gibbs quadrature preflight.
No physical acquisitions; no actual time arrow data."""
from passive_split_poisson_qmc import *
from static_active_triad_hodge import setup,get
from scipy.interpolate import CubicHermiteSpline
from scipy.stats import qmc
from scipy.special import ndtri
from scipy.optimize import brentq

def conditional(M,root):
    # even fieldless conditional Gibbs, x in fixed grid; derivative of the mean from covariance identity
    n=M.N;iz=M.i0;K=M.K;r=float(M.rs[0]);u=M.u
    z0=ndtri(np.clip(qmc.Sobol(n-1,scramble=True,seed=root).random_base2(9),1e-15,1-1e-15))
    Z=np.zeros((len(z0),n),complex);Z[:,iz+1:]=(z0[:,iz:]+1j*z0[:,:iz])/np.sqrt(2);Z[:,:iz]=Z[:,iz+1:][:,::-1].conj()
    grid=np.linspace(0,5,21);means=[];ders=[];ess=[]
    for x in grid:
        mass=brentq(lambda m:m-r-u*x*x/2-u/2*np.sum(1/(K[K>0]+m)),r+u*x*x/2,r+u*x*x/2+u/2*np.sum(1/(K[K>0]+r))+1)
        X=Z/np.sqrt(np.where(K>0,K+mass,1));X[:,iz]=x
        rows=[]
        for j in range(0,len(X),32):
            Y=X[j:j+32];F=M.field(Y);norm=np.sum(abs(Y)**2,1)-x*x
            lw=(mass-r)*norm/2-u*np.mean(F**4,axis=(-3,-2,-1))/24
            B0=M.g*np.sum(abs(Y)**2*K,axis=1)
            Ux=r*x+u/6*np.mean(F**3,axis=(-3,-2,-1))
            rows.append(np.stack([lw,B0,Ux],axis=1))
        d=np.concatenate(rows);w=np.exp(d[:,0]-logsumexp(d[:,0]));b=w@d[:,1];ux=w@d[:,2]
        means.append(b);ders.append(-w@((d[:,1]-b)*(d[:,2]-ux)));ess.append(1/(w@w))
    xx=np.r_[-grid[:0:-1],grid];yy=np.r_[means[:0:-1],means];dd=np.r_[-np.array(ders[:0:-1]),ders];dd[len(grid)-1]=0.
    return CubicHermiteSpline(xx,yy,dd),dict(grid=grid.tolist(),mean=means,derivative=ders,ESS=ess)

def high_parts(M,X,B,P,cam):
    ps=CAM[cam];ids=[M.idx[p]for p in ps];rates=M.K[ids]+M.m[0]
    z=X[:,ids]/S;x=to_real(z);b=to_real(B[:,ids]/S);p=to_real(P[:,ids]/S)
    a=float(M.m[0]-M.rs[0]);dr=to_real(a*z);lp=to_real(a*P[:,ids]/S);lt=to_real(a*B[:,ids]/S)
    J=np.broadcast_to(a*np.eye(6),(len(X),6,6)).copy();parts=[(dr,lp,lt,J)]
    cuts=sorted(set([45,min(90,int(M.K.max())),int(M.K.max())]));last=None
    for cut in cuts:
        mask=(M.K<=cut)&(M.K>0);ns=int(mask.sum())
        F,FP,FB=M.field(np.stack([X*mask,P*mask,B*mask]))
        Q,QP,QB=M.modes(np.stack([F**3,F*F*FP,F*F*FB]))
        dr=to_real(-M.u/6*Q[:,ids]/S);lap=-M.u*ns*X[:,ids]
        lp=to_real((-M.u/2*QP[:,ids]+lap)/S);lt=to_real((-M.u/2*QB[:,ids]+lap)/S)
        sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3;J=np.zeros((len(X),6,6))
        for j,q in enumerate(ps):
            d1=(np.array(ps)-np.array(q))%M.P;d2=(np.array(ps)+np.array(q))%M.P
            a1=-M.u/2*sq[:,d1[:,0],d1[:,1],d1[:,2]];a2=-M.u/2*sq[:,d2[:,0],d2[:,1],d2[:,2]]
            J[:,:,2*j]=to_real((a1+a2)*(S[j]/S));J[:,:,2*j+1]=to_real(1j*(a1-a2)*(S[j]/S))
        cur=(dr,lp,lt,J);parts.append(cur if last is None else tuple(a-b for a,b in zip(cur,last)));last=cur
    return x,b,p,parts

def eval_high(M,X,B,P,cam):
    x,b,p,parts=high_parts(M,X,B,P,cam);rates=tuple(float(M.K[M.idx[q]]+M.m[0])for q in CAM[cam]);orig=evaluate(M,X,B,cam);rp=evaluate(M,X,P,cam)
    lp=[];lt=[]
    for fun in lowfun(cam):
        v=np.stack([np.broadcast_to(q,(len(X),))for q in fun(*x.T)],axis=1);lp.append(np.sum(v[:,1:7]*p,axis=1)+v[:,7]);lt.append(np.sum(v[:,1:7]*b,axis=1)+v[:,7])
    lp=np.stack(lp,1);lt=np.stack(lt,1);vals=[]
    for i,fun in enumerate(basis(cam,rates)):
        y=np.stack([np.broadcast_to(v,(len(x),))for v in fun(*x.T)],axis=1);C=y[:,:6];Jc=y[:,6:42].reshape(len(X),6,6);lap=y[:,42:]
        LCp=np.einsum('nij,nj->ni',Jc,p)+lap;LCt=np.einsum('nij,nj->ni',Jc,b)+lap
        pp=[];tt=[]
        for dr,Lp,Lt,J in parts:
            cr=2*np.einsum('nij,nij,j->ni',Jc,J,np.repeat(D,2))
            pp.append((LCp*dr+C*Lp+cr).reshape(len(X),3,2).sum(2));tt.append((LCt*dr+C*Lt+cr).reshape(len(X),3,2).sum(2))
        vals.append([rp[:,i,1],orig[:,i,1]-rp[:,i,1],np.c_[np.concatenate(pp,axis=1),lp],np.c_[np.concatenate(tt,axis=1),lt]])
    return tuple(np.stack([v[j]for v in vals],axis=1)for j in range(4))

def dual_high(M,X,P,active,pre):
    # sym cubic exact scalar primitives fully independent of zero coordinate
    _,G=get(M,X,pre);G=G[:,:7];G[:,:,M.i0]=0.
    phi=np.einsum('nki,ni->nk',G,X.conj()).real/3
    Lp=np.einsum('nki,ni->nk',G,P.conj()).real
    V=np.einsum('nki,ni->nk',G,active.conj()).real
    E=np.einsum('nki,nli->nkl',G,G.conj()).real
    return phi,Lp,V,E

def gather_high(M,X,pre):
    vals=[];dvals=[];raw=[]
    for j in range(0,len(X),10):
        Y=X[j:j+10];B=drift(M,Y);P,A=decompose(M,Y,B)
        oo=[eval_high(M,Y,B,P,cam)for cam in CAM]
        vals.append([np.stack([q[i]for q in oo])for i in range(4)])
        # dense triad algebra uses small batch internal
        dv=[]
        for i in range(0,len(Y),4):dv.append(dual_high(M,Y[i:i+4],P[i:i+4],A[i:i+4],pre))
        dvals.append([np.concatenate([q[k]for q in dv],axis=0)for k in range(4)])
        raw.append(np.c_[Y[:,M.i0].real,-np.einsum('ni,ni->n',A,P.conj()).real,-P[:,M.i0].real])
    return [np.concatenate([q[i]for q in vals],axis=1)for i in range(4)],[np.concatenate([q[i]for q in dvals],axis=0)for i in range(4)],np.concatenate(raw)
def main(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:]
    roots=[];splines=[]
    for seed in ROOTS:
        X,lw,m=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw));spline,rec=conditional(M,seed);splines.append((spline,rec))
        a,b,c=gather_high(M,X,pre);roots.append((a,b,c,w))
    out=[]
    for held in range(2):
        tr=1-held;d,v,z,w=roots[tr];dh,vh,zh,wh=roots[held];p,aa,Lp,Lt=d
        co=np.empty((2,len(PAIRS),Lp.shape[-1]))
        for cam in range(2):
            for k in range(len(PAIRS)):co[cam,k]=ls(Lp[cam,:,k],p[cam,:,k],w)
        Ee=np.einsum('n,nij->ij',w,v[3]);b=-np.einsum('n,ni->i',w,v[2]);sd=np.sqrt(np.maximum(np.diag(Ee),1e-20));beta=np.linalg.solve(Ee/sd[:,None]/sd[None,:]+1e-5*np.eye(len(sd)),b/sd)/sd
        p,aa,Lp,Lt=dh;R0=p-np.einsum('cnki,cki->cnk',Lp,co);rg=aa-np.einsum('cnki,cki->cnk',Lt-Lp,co)
        chi=vh[0]@beta;Rchi0=zh[:,1]-vh[1]@beta
        assert np.max(abs(zh[:,0]))<=5.
        spline=splines[tr][0];m=spline(zh[:,0]);mp=spline(zh[:,0],1)
        Rchi=Rchi0+mp-m*zh[:,2]
        K=rg-chi[None,:,None]*R0
        eta=9+PARAM[R][0];e0=np.sqrt(np.einsum('n,cnk->ck',wh,R0*R0));e1=np.sqrt(wh@(Rchi*Rchi))
        old=np.sqrt(wh@(Rchi0*Rchi0));mean=np.einsum('n,cnk->ck',wh,K);raw=np.einsum('n,cnk->ck',wh,rg)
        print(R,held,'conditional dual RMS raw/centered',old,e1,'B corrected',mean[1,[2,4,5]].tolist(),'nominal high product',(e0*e1/eta)[1,[2,4,5]].tolist(),flush=True)
        out.append(dict(held=held,eta=eta,raw_dual_RMS=float(old),conditional_dual_RMS=float(e1),primal_RMS=e0.tolist(),nominal_error=(e0*e1/eta).tolist(),corrected=mean.tolist(),uncorrected=raw.tolist(),beta=beta.tolist(),conditional_ess_min=float(min(splines[tr][1]['ESS']))))
    (HERE/f'R{R}_passive_conditional_high_dual_qmc.json').write_text(json.dumps(dict(R=R,scope='known passive Gibbs mathematical QMC, high-only trials with exact conditional centering structure; conditional spline and moments nominal, no physical acquisitions or strict actual active KL',conditional_grids=[x[1]for x in splines],roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
