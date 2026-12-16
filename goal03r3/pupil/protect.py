"""Complex line amplitudes and a real elliptic control on the same white ball."""
from primal import *
import tiltball,fastweak
k0=np.abs(gate.coef)*np.exp(gate.slog.real)
lin1,lin2,lin3,lin4=[k0@(u**k) for k in range(1,5)]
LOm=np.load(base/'forms.npz')['LO']
lbeta=np.sqrt(beta@LOm**2)
factor=np.sqrt(np.sum(1/beta[:,:63],1))
def coeffs(env,x,g,prefilled=None):
    data,terms,G=env.jet(x,g) if prefilled is None else prefilled
    lin,Zs,grad,active=env.products(terms)
    del terms
    lo_t=env.LO
    n=len(x)
    def take(k):return np.ascontiguousarray(data[:,k:k+len(q2),:7].transpose(0,2,1))
    X,H,W,J=[take(k) for k in (15,25,35,45)]
    head=gate.coef*np.exp(gate.slog+X[:,0].real@q2[:,None]*(1j*u)+H[:,0].real@B)
    g0=np.column_stack([(head@(1j*u)).real[:,None]*q2,(head@B.T).real])
    gc=np.einsum('bk,btk->bt',g0,np.concatenate([X,H],axis=2))
    gc[:,0]=head.sum(1).real
    m0=lam*grad
    m0[:,:5]+=lin
    m0[:,:12,1]+=lam*h*active[:,:,0]
    for i in range(2):
        v=np.zeros((n,13),complex)
        for k in range(7):v[:,k:k+7]+=data[:,10+i,k,None]*gc
        m0[:,:,i]+=v[:,:,None]*lo_t
    d=data[:,:,0].real
    p=x[:,:123]
    slope=np.sqrt(norm((Q*p-G)/np.sqrt(Q)))
    wt=.5*d[:,1]-d[:,0]
    def pair(y):return abs(y@q2),abs(y)@(q2*q2*4*h)
    Y=abs(data)
    de=Y[:,7].copy();de[:,0]=0.
    def arr(y):return [y[:,i] for i in range(y.shape[1])]
    def fix(y):return np.pad(y,((0,0),(0,19-y.shape[1])))
    def nrm(y,i,j):
        m=y[:,:,i]
        s=(abs(m)**2)@beta[j]
        return [np.sqrt(np.maximum(0,s-abs(m@b[j])**2)),np.sqrt(s)]
    coef=[Y[:,3],Y[:,6],Y[:,8],Y[:,9],*arr(Y[:,10:15]),de,*pair(W),abs(J)@q2,abs(gc)]
    for ar in (m0,Zs,lam*h*active):
        for i in range(2):
            for j in ([i] if ar is m0 else ([1-i] if ar is not Zs else [i,1-i])):
                coef.extend(nrm(ar,i,j))
    coef.extend([abs(lam*h*active[:,:,1].sum(-1)),abs(Zs[:,:,0].sum(-1)),abs(Zs[:,:,1].sum(-1))])
    coef.extend(arr(fastweak.major(p,g[:,:123])))
    meta=np.stack((p,G),1)
    return np.ascontiguousarray(np.stack([fix(xx) for xx in coef],1)),wt,slope,d[:,7],meta
def bound(raw,scale,rad,split=False):
    co,wt,slope,ell,meta=raw
    power=(scale[:,None]**np.arange(19)).T
    vals=(co.reshape(-1,19)@power).reshape(len(wt),-1,len(scale)).transpose(1,0,2)
    (f2,s,L,dL,p0,p1,p2,j0,j1,de,W1,W2,U2,C,me,be,mo,bo,ze,be0,zeo,be1,zo,bo1,zoe,bo0,geo,bgo,goe,bge,dge,dze,dzo,se,so)=vals
    tr,ix=np.unique(rad,return_inverse=True)
    d0=tiltball.d0(meta[:,0],meta[:,1],tr)[:,ix]
    h1=lin1*W1+lin2*W2
    h2=lin1*U2+.5*(lin2*W1*W1+2*lin3*W1*W2+lin4*W2*W2)
    ap=.00025*f2
    loss=.082*(ap/cost)**2
    B1=np.exp(1/16)*np.sqrt(1+16*ap)
    # Periodic extension plus gate. Choice of exponent made before direction.
    k=np.where(scale<.8,8.,np.where(scale<1.1,6.,np.where(scale<1.5,4.,2.)))
    eps=.00457+dL+1.5/k*((k-1)/k)**(k-1)*(L/1.5)**k
    eps=np.where(scale>1.55,1.005,eps)
    y=np.minimum(0.,ell[:,None]-.15*rad)
    cut=np.maximum(.06,np.maximum(0.,lam-np.exp(y)*(1+ell[:,None]-y))+np.exp(y)*de)
    cut=np.where(scale>1.55,.94,cut)
    diff=ap+.5*s*s
    ce=cut+lam*diff
    co1=cut*s+lam*(ap*s+s**3/6)
    pe=eps*(p0+p2)+j0
    po=eps*p1+j1
    te=p0*(d0+h2)+p1*h1+p2*1.005+B1*(pe+s*po)
    to=p1*(d0+h2+loss*C)+(p0+p2)*h1+B1*(po+s*pe)
    even=me+goe+le*te+B1*(ce*ze+co1*zoe)
    odd1=mo+geo*loss+lo*to+B1*(ce*zo+co1*zeo)
    if split:
        return np.stack((me+goe,le*p0*d0,le*B1*pe,B1*ce*ze,B1*co1*zoe,even,mo+geo*loss,lo*B1*s*pe,lo*B1*po,B1*ce*zo,B1*co1*zeo,odd1),1)
    be=be+bge+lbeta[0]*te+B1*(ce*be0+co1*bo0)
    bo=bo+bgo*loss+lbeta[1]*to+B1*(ce*bo1+co1*be1)
    w=np.exp(np.minimum(1.5,wt[:,None]+slope[:,None]*rad+.25*rad**2))
    direct=p0*h2+p1*h1+p2*1.005+B1*((eps*p0+j0)*diff+eps*p2+s*po)
    d=dge+abs(LOm.sum())*direct+B1*(diff*dze+co1*dzo)
    m=(factor[0]*se*be+d+factor[1]*so*bo)*w/1.313
    return 1e6*np.stack((even*np.sqrt(w/1.273),odd1*np.sqrt(w/1.273),m),1)
def batch(n,j):
    env=Pupil()
    rng=np.random.default_rng(1134429+37*j)
    start=time.perf_counter()
    raw=[np.concatenate(z) for z in zip(*(coeffs(env,*draw(rng,32,True)) for _ in range(n)))]
    np.savez_compressed(Path(tempfile.gettempdir())/('pupil_%02d.npz'%j),**dict(zip(('co','wt','slope','ell','meta'),raw)))
    print('n, index, sec',len(raw[0]),j,time.perf_counter()-start,flush=True)
def read(js):
    return [np.concatenate(z) for z in zip(*(list(np.load(Path(tempfile.gettempdir())/('pupil_%02d.npz'%j)).values()) for j in js))]
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p:p.starmap(batch,[(int(sys.argv[1]),j) for j in range(int(sys.argv[2]))])
