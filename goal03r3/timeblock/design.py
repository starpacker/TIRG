"""Nonuniform forward prices for the A ordered-edge certificate. Proposal only."""
from pathlib import Path
import os,sys,time
here=Path(__file__).resolve().parent
source=here.parent/'weakdual/spectrum'
sys.path.insert(0,str(source))
import fit
from fit import n,k0,m0,omega,c,s,U0,Q,I,S,np,minimize,logsumexp
# pre/post relative costs for searching only. The proof uses exact prices externally.
R=np.array([.135,.267])**2
V=np.array([5.332,.936])
A=np.array([.76,.80])
weights=np.array([[1.,1.,1.],[0.,.125,1.]])
regime=np.array([0]*48+[1]*15)
masks=weights[regime]
def inputs():
    with np.load(source/'candidate3.npz') as z:
        x=z['x']
    return np.r_[np.zeros(4),x]
def matview(x):
    k,W,nu,L=fit.matview(x[4:])
    prices=x[:6].reshape(3,2)*k0
    K=masks@prices
    return K,W,nu,L,prices
def matrices(K,W,nu,lam):
    lam=lam[:,None,None]
    H=I-lam*S
    d2=1-lam**2
    out=[]
    for q in range(2):
        x=K[:,q]
        A0=c*W[q]+s*W[1-q]
        y=H[:,1:]@Q[q].T
        left=np.linalg.solve(W[q]+d2*np.diag(x[1:]),W[q]@y)
        D=y.transpose(0,2,1)@(x[None,1:,None]*left)
        D+=x[0]*np.outer(Q[q,:,0],Q[q,:,0])[None]
        D-=Q[q,:,:-1]@A0@Q[q,:,:-1].T
        D-=nu[q]*U0[q]
        out.append(((D+D.transpose(0,2,1))/2,y,left))
    return out

def fg(x,lam,eps,punish=3.):
    K,W,nu,L,z0=matview(x)
    D=matrices(K,W,nu,lam)
    e,z=np.linalg.eigh(np.array([q[0] for q in D]))
    top=-e/eps
    area=np.logaddexp(logsumexp(top),0.)
    weight=punish*np.exp(top-area)
    g0=weights.T@np.array([R*A,R*(1-A)])/(k0@R)
    price=np.sum(z0*g0)+(m0/nu)@V/(m0@V)
    a=g0*k0
    r=-m0*V/(m0@V)/nu**2
    gw=np.zeros_like(W)
    for q in range(2):
        l,j=np.nonzero(weight[q]>1e-14)
        if not len(l):continue
        f=z[q,l,:,j]*np.sqrt(weight[q,l,j])[:,None]
        y=np.einsum('ijk,ik->ij',D[q][1][l],f)
        h=np.einsum('ijk,ik->ij',D[q][2][l],f)
        p=f@Q[q]
        a[:,q]-=k0[q]*(masks.T@np.r_[p[:,0]@p[:,0],(h*h).sum(axis=0)])
        r[q]+=np.sum(f*(f@U0[q]))
        g=(y-h)/np.sqrt(np.maximum(1e-20,1-lam[l,None]**2))
        g[abs(lam[l])==1]=0.
        t=p[:,:-1].T@p[:,:-1]
        gw[q]+=c*t-g.T@g
        gw[1-q]+=s*t
    gl=((gw@L)*np.sqrt(omega)[:,:,None])*.5
    grad=np.r_[a.ravel(),r,(gl+gl.transpose(0,2,1)).ravel()]
    return price+area*eps*punish,grad
def loss(z,m):
    ef=weights.T@np.array([R*A,R*(1-A)])
    return ((z*ef).sum()*(m@V)/((np.array([.812,.569])@R)*(np.array([319000,709000])@V)))**.5
def peaks(K,W,nu,steps=501):
    lam=np.linspace(-1,1,steps)
    rows=np.concatenate([np.array([np.linalg.eigvalsh(d[0])[:,0] for d in matrices(K,W,nu,z)]) for z in np.array_split(lam,max(1,steps//40))],axis=1)
    values=[]
    for q in range(2):
        f=rows[q]
        ix=np.flatnonzero((f<=np.r_[np.inf,f[:-1]]) & (f<=np.r_[f[1:],np.inf]))
        ix=ix[np.argsort(f[ix])[:8]]
        print('peaks',q,*[(round(float(lam[i]),6),round(float(f[i]),6)) for i in ix])
        values.append((lam[ix],f[ix]))
    return values
def solve(name):
    lam=np.array([-1,-.995,-.985,-.975,-.95,-.9,-.82,-.75,-.6,-.25,0,.3,.6,.8,.9,.95,.97,.98,.99,.997,1.])
    x=inputs()
    v,g=fg(x,lam,.008)
    for z in (g/np.linalg.norm(g),np.random.default_rng(1205603).normal(size=x.size)):
        val=(fg(x+1e-6*z,lam,.008)[0]-fg(x-1e-6*z,lam,.008)[0])/2e-6
        print('gradient',val,g@z)
        assert abs(val-g@z)<1e-5
    bounds=[(0,2.)]*4+[(.025,2.)]*2+[(.2,3)]*2+[(None,None)]*(len(x)-8)
    best=2.
    for iteration,(eps,iters) in enumerate(((.006,90),(.001,170),(.00032,240),(.00009,260))):
        start=time.time()
        z=minimize(fg,x,args=(lam,eps),method='L-BFGS-B',jac=True,bounds=bounds,
            options=dict(maxiter=iters,gtol=1e-9,ftol=1e-13,maxcor=15))
        x=z.x
        K,W,nu,L,k=matview(x)
        mode=peaks(K,W,nu)
        lam=np.unique(np.concatenate([lam]+[v[y<.05] for v,y in mode]))
        m=m0/(nu+np.array([y[0] for v,y in mode])-.002)
        value=loss(k,m)
        print('step',iteration,'seconds',time.time()-start,'relative',value,'k',k,'m',m,flush=True)
        if 0<value<best:
            np.savez(here/name,W=W,k=k,m=m,x=x)
            best=value
if __name__=='__main__':
    assert len(sys.argv) in (2,4)
    if len(sys.argv)>2:A[:]=list(map(float,sys.argv[2:]))
    path=sys.argv[1]+'.npz'
    assert not (here/path).exists()
    solve(path)
