"""Fixed camera finite-gap residual certificate diagnostic, no trajectory acquisition."""
from static_neutral_skew_second_control import *
import gzip
from numpy.polynomial.legendre import leggauss

@lru_cache(None)
def obs_basis(cam,rates):
    x=sy.symbols('x:6',real=True);z=[x[2*i]+sy.I*x[2*i+1]for i in range(3)]
    n=CLOSURE[cam];k=abs(n);g=sy.expand(sy.re(sy.prod((z[i] if n[i]>0 else sy.conjugate(z[i]))**int(k[i])for i in range(3))))
    f=[x[2*i]**2+x[2*i+1]**2-2*float(D[i])/rates[i]for i in range(3)]+[g]
    out=[]
    for q in f:
        C=[sy.diff(q,v)for v in x];Jc=[[sy.diff(a,v)for v in x]for a in C]
        lap=[sum(float(D[i//2])*sy.diff(a,v,2)for i,v in enumerate(x))for a in C]
        out.append(sy.lambdify(x,[q]+C+sum(Jc,[])+lap,modules='numpy',cse=True))
    return out
def full_gradient(M,X,cam):
    ps=CAM[cam];ids=[M.idx[p]for p in ps];ix=np.arange(M.i0+1,M.N);im=M.N-1-ix
    rates=M.K[ids]+M.m[0];F=M.field(X);sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
    Z=[];J=[]
    for i,p in enumerate(ps):
        j=M.idx[p];diff=np.array(p)-M.keys;indices=np.array([M.idx.get(tuple(v),-1)for v in diff]);cc=np.zeros_like(X);ok=indices>=0;cc[:,ok]=X[:,indices[ok]]
        mod=diff%M.P
        C=-M.u/2*sq[:,mod[:,0],mod[:,1],mod[:,2]]+M.g*(M.K+9*(diff*diff).sum(1)-M.K[j])*cc
        C[:,j]+=float(M.m[0]-M.rs[0])
        def cv(a):
            o=np.zeros((len(a),M.N),complex);o[:,0]=a[:,M.i0];o[:,1::2]=(a[:,ix]+a[:,im])/np.sqrt(2);o[:,2::2]=1j*(a[:,ix]-a[:,im])/np.sqrt(2);return o
        q=cv(C)/S[i];J.extend([q.real,q.imag])
        Zc=np.zeros((1,M.N),complex);Zc[:,j]=1.;zc=cv(Zc)[0]/S[i];Z.extend([zc.real,zc.imag])
    return np.stack(Z),np.stack(J,axis=1)
def evaluate_gap(M,X,B,cam):
    x,b,dr,Ldr,J=parts(M,X,B,cam)
    rates=tuple(float(M.K[M.idx[p]]+M.m[0])for p in CAM[cam]);Z,JD=full_gradient(M,X,cam)
    out=[];grads=[]
    for fun in obs_basis(cam,rates):
        qq=np.stack([np.broadcast_to(v,(len(X),))for v in fun(*x.T)],axis=1)
        f=qq[:,0];C=qq[:,1:7];Jc=qq[:,7:43].reshape(len(X),6,6);lap=qq[:,43:]
        LC=np.einsum('nij,nj->ni',Jc,b)+lap
        r=np.einsum('ni,ni->n',C,dr)
        Lr=np.einsum('ni,ni->n',LC,dr)+np.einsum('ni,ni->n',C,Ldr)+2*np.einsum('nij,nij,j->n',Jc,J,np.repeat(D,2))
        gf=C@Z
        gr=np.einsum('ni,nij->nj',C,JD)+np.einsum('ni,nij->nj',dr,Jc)@Z
        out.append(np.stack([f,r,Lr],axis=-1))
        grads.append(np.stack([np.sum(gf*gf,1),np.sum(gf*gr,1),np.sum(gr*gr,1)],axis=-1))
    return np.stack(out,axis=1),np.stack(grads,axis=1)
def check_gap():
    M=FieldStrang(3,*PARAM[3],H).model;v=np.arange(M.N)-M.i0;X=(.001*np.cos(v)+.001j*np.sin(v))[None,:];p=M.i0+2;Y=np.zeros_like(X);Y[:,p]=1/np.sqrt(2);Y[:,M.N-1-p]=1/np.sqrt(2)
    Z,J=full_gradient(M,X,'B');h=1e-6
    def dd(X):
        ids=[M.idx[p]for p in CAM['B']];return to_real((drift(M,X)[:,ids]+X[:,ids]*(M.K[ids]+M.m[0]))/S)
    col=1+2*(p-M.i0-1)
    err=np.max(abs(J[:,:,col]-(dd(X+h*Y)-dd(X-h*Y))/(2*h)));assert err<1e-8,err
    print('full low residual row gradient finite difference max',err,flush=True)

def audit(data,grad,rates,t,Jctrl):
    # data (camera,sample,feature, f/r/Lr), grad (camera,sample,feature,gf²,gf.gr,gr²)
    out=[];q,w=leggauss(24);s=t*(q+1)/2;w=w*t/2
    for cam in range(2):
        d=data[cam];en=grad[cam].mean(0);a=2*np.array(rates[cam]);a=np.r_[a,np.dot(abs(CLOSURE[list(CAM)[cam]]),rates[cam])]
        # centered reference mode radial test; any constant shift is legitimate at true stationarity.
        e=np.exp(-s[:,None]*a);k=-np.expm1(-s[:,None]*a)/a
        eT=np.exp(-t*a);kT=-np.expm1(-t*a)/a
        cov=np.einsum('nfi,ngj->fgij',d,d)/len(d)
        M=np.einsum('nfi,nfj->fij',d,d)/len(d)
        rr=[]
        for i in range(3):
            j=3;C=cov[i,j]
            Jraw=(a[i]-a[j])*C[0,0]+C[0,1]-C[1,0]
            J=Jctrl[cam,i]
            # damping trial value using stationarity-equivalent controlled J estimate.
            D0=kT[j]*J+(eT[j]-eT[i]-kT[j]*(a[i]-a[j]))*C[0,0]+(kT[j]-kT[i])*C[1,0]
            es=e[::-1] # Gauss nodes symmetric
            ks=k[::-1]
            cor=np.dot(w,es[:,i]*k[:,j])*C[0,2]-np.dot(w,es[:,j]*k[:,i])*C[2,0]
            cor+=np.dot(w,ks[:,i]*k[:,j])*C[1,2]-np.dot(w,ks[:,j]*k[:,i])*C[2,1]
            # forward residual r_u=-k Lr, dual trial = same forward run reversed.
            # true dual norm <= ||d_t u+Lu||/sqrt(lambda)+2 sqrt(E(u)).
            vals=[]
            for m in (.25,.5,1.,2.,4.):
                lam=m/t
                cf=np.stack([-2*a[None,:]*e,2*e,k],axis=-1)
                dual=np.sqrt(np.maximum(0,np.einsum('tfi,fij,tfj->tf',cf,M,cf))/lam)+2*np.sqrt(np.maximum(0,e*e*en[None,:,0]+2*e*k*en[None,:,1]+k*k*en[None,:,2]))
                # v(s)=u(t-s) and weight exp(-lambda(t-s)).
                dv=np.sqrt(np.einsum('t,tf->f',w*np.exp(-2*lam*s),dual**2))
                fu=np.sqrt(np.einsum('t,tf->f',w*np.exp(2*lam*(t-s)),k*k*M[None,:,2,2]/lam))
                err=dv[i]*fu[j]+dv[j]*fu[i]
                vals.append([m,float(err)])
            best=min(v[1]for v in vals)
            direct=(np.sqrt(M[i,0,0])*np.sqrt(M[j,2,2])*np.dot(w,k[:,j])+np.sqrt(M[j,0,0])*np.sqrt(M[i,2,2])*np.dot(w,k[:,i]))
            rr.append(dict(Jraw=float(Jraw),Jcontrolled=float(J),trial=float(D0+cor),uncorrected_trial=float(D0),correction=float(cor),product_error_nominal=best,raw_forward_error_nominal=float(direct),error_candidates=vals,nominal_sign_certified=bool(abs(D0+cor)>best)))
        out.append(rr)
    return out
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;prior=json.loads(gzip.decompress((HERE/f'R{R}_static_neutral_skew_second_control.json.gz').read_bytes()))['results'];roots=[];pins=[]
    rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()]
    for root,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256'])
        Q=np.load(p)['snapshots'];lev=[]
        for l in range(2):
          vv=[];gg=[]
          for c in range(N):
            X=Q[l,:,c,:];o=[]
            for j in range(0,len(X),8):
                Y=X[j:j+8];B=drift(M,Y);o.append([evaluate_gap(M,Y,B,cam)for cam in CAM])
            vv.append(np.concatenate([np.stack([a[0]for a in q])for q in o],axis=1))
            gg.append(np.concatenate([np.stack([a[1]for a in q])for q in o],axis=1))
          f=prior[1-root]['coarse_fine'][l];JC=(np.array(f['mean'])*np.array(f['normalization'])[...,None])[:,[2,4,5],1]
          data=np.concatenate(vv,axis=1);grad=np.concatenate(gg,axis=1)
          lev.append({str(t):audit(data,grad,rates,t,JC)for t in (.004,.001,.00025)})
        roots.append(lev)
    for r,lev in enumerate(roots):
        z=lev[1]['0.004'];print(R,r,'B fixed lag [(trial,product error,direct error)]',[(q['trial'],q['product_error_nominal'],q['raw_forward_error_nominal'])for q in z[1]],flush=True)
    (HERE/f'R{R}_static_finite_gap_primal_dual.json').write_text(json.dumps(dict(R=R,scope='old approved unordered static snapshots, all moments finite-step plug-in; fixed .004 gap and shorter analytic diagnostics only; true parabolic residual formulas not population certified; no new acquisitions',raw_sha256=pins,roots=roots),indent=2)+'\n')
if __name__=='__main__':
    check_gap()
    for R in PARAM:main(R)
