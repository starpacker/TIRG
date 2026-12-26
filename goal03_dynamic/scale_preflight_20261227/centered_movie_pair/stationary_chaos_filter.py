"""Exact physical chaos exclusion; deterministic Gaussian tilt screen for approximate ν3 rank2.
No physical KL. The stationary law is not replaced by the Gaussian.
"""
from continuous_cubic_projection import *
from strato_quadratic_control import hcoef

# symmetric raw endpoint rank3 coefficients in ordered triad basis
r3e=np.zeros(len(D))
for x,c0 in zip(T,coef):
    pp=list(set(itertools.permutations(x.tolist())))
    for k,l,m in pp:r3e[tri_lookup[k,l]]+=c0/len(pp)
assert abs(r3e.sum()-coef.sum())<1e-10

class UncondTilt:
    def __init__(self,mode=None,F=None,theta=0.):
        self.B=1
        self.mode=mode
        if mode is not None:
            self.ii=np.array([mode,122-mode]);self.ki=int(np.where(obs==mode)[0][0])
            R=RC[self.ki];self.F=theta*F@np.linalg.inv(np.eye(5)-theta*R@F)
            assert np.max(abs(self.F-self.F.T))<1e-11
    def m(self,t):
        a=np.zeros((1,N),complex);return a,a.copy()
    def cv(self,t,s):
        d=t-s;out=np.exp(-q*abs(d))/q;do=-q*np.sign(d)*out
        if self.mode is not None:
            q0=q[self.mode];d1=t-Tf;d2=s-Tf
            x=np.exp(-q0*abs(d1))/q0;y=np.exp(-q0*abs(d2))/q0
            dx=-q0*np.sign(d1)*x
            out[self.ii]+=x@self.F@y;do[self.ii]+=dx@self.F@y
        return out,do
    def local(self,t):return self.cv(t,t)

def odd_full(C,J=3):
    out=np.zeros((C.B,3));dyn=out.copy()
    for s in [0.,.016]:
        M,_=C.m(s);v,_=C.local(s);r1,r2=coeff_endpoint(M,v)
        out+=integrate_A(C,s,.5*r1,.5*r2,.5*np.broadcast_to(r3e[None],(C.B,len(D))),J)
    for a,b0 in zip(Tf[:-1],Tf[1:]):
        x,w=gauss(a,b0,J)
        for s,ww in zip(x,w):
            m,_=C.m(s);v,_=C.local(s);A,B,T3=coeff(m,v,True)
            dyn+=ww*integrate_A(C,s,A,B,T3,J)
    return out,dyn

def e_local(v):
    # E even local log integrand and directional gradient in diagonal covariance.
    V=v.sum();d=c1-V/2
    meanO=np.sum((G*K-b/2)*v)-c_b
    grid=np.zeros((13,13,13));grid[coords]=v
    wfield=ifftn(grid)*13**3
    V2=fftn(wfield**2).real/13**3;V3=fftn(wfield**3).real/13**3
    normE=d*d*V+np.sum(V3[coords])/6
    normO=meanO**2+2*np.sum(dk**2*v[None,:]*v[safe]*mask)
    e=.5*d*np.sum(q*v)-.25*(normE+normO)-.5*N*d
    g1=.5*(d*q-.5*np.sum(q*v))
    gcubic=.5*np.sum(V2[grididx],axis=0)
    gnormE=d*d-d*V+gcubic
    gnormO=2*meanO*(G*K-b/2)+4*np.sum(dk**2*v[safe]*mask,axis=0)
    g=g1-.25*(gnormE+gnormO)+N/4
    return e,g

def e_init(v):
    d=v.sum()-trq
    return np.sum(aq*(v-1/q))-d*d/8,aq-d/4

def even_full(C,J=3):
    v0,_=C.local(0.);vt,_=C.local(.016)
    Ae=.5*np.sum(hcoef*(v0-vt))
    E=0.;cov=0.
    def price(t,f):
        v,_=C.local(t);c0,_=C.cv(t,0.);ct,_=C.cv(t,.016)
        e,g=f(v);dv=hcoef*(c0*c0-ct*ct)
        return e,np.sum(g*dv)
    for t in [0.,.016]:
        e,d=price(t,e_init);E+=.5*e;cov+=.5*d
    for s,z in zip(Tf[:-1],Tf[1:]):
        x,w=gauss(s,z,J)
        for t,ww in zip(x,w):
            e,d=price(t,e_local);E+=ww*e;cov+=ww*d
    return Ae,Ae*E+cov

def poly_expect(C,J=3):
    a,b=even_full(C,J);r,d=odd_full(C,J)
    return np.array([a,b,r.sum(),d.sum(),a+b+r.sum()+d.sum()])

def bases():
    E=np.array([[1,0,0,0,1],[0,1,0,1,0],[0,0,np.sqrt(2),0,0]],float).T/np.sqrt(2)
    O=np.array([[1,0,0,0,-1],[0,1,0,-1,0]],float).T/np.sqrt(2)
    out=[];wh=[]
    for k in obs[obs>61]:
        j=np.where(obs==k)[0][0];R=RC[j]
        def ortho(X):
            D,U=np.linalg.eigh(X.T@R@X)
            return X@U@np.diag(D**-.5)@U.T
        X=ortho(E);Z=ortho(O)
        assert np.max(abs(X.T@R@Z))<1e-12
        for a in range(3):
            for b in range(2):
                F=(np.outer(X[:,a],Z[:,b])+np.outer(Z[:,b],X[:,a]))/np.sqrt(2)
                out.append((int(k),F));wh.append((int(k),X[:,a],Z[:,b]))
    return out,wh

def feature(cam,wh):
    return np.column_stack([np.sqrt(2)*((a@cam[:,:,np.where(obs==k)[0][0]]).conj()*(b@cam[:,:,np.where(obs==k)[0][0]])).real for k,a,b in wh])

def camera(seed,outer=32):
    rng=np.random.default_rng(seed);A,Pc=camera_operator(.004);ret=[]
    for i in range(0,outer,8):
        B=8;x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(4)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        c=(A@np.concatenate([x[None,:,obs],z[:,:,obs],eta],axis=0).transpose(2,0,1)).transpose(1,2,0)
        ret.append(c)
    return np.concatenate(ret,axis=1)

def run():
    start=time.time()
    # local analytic covariance-gradient independent finite diff audit.
    v=1/q*.94;e,g=e_local(v);dr=np.linspace(-1,1,N)**2;h=1e-6
    ea=(e_local(v+h*dr)[0]-e_local(v-h*dr)[0])/(2*h)
    assert abs(ea-g@dr)<1e-7
    zero=poly_expect(UncondTilt())
    assert np.max(abs(zero))<1e-11
    ba,wh=bases();vals=[];checks=[]
    for i,(k,F) in enumerate(ba):
        h=.001
        d=(poly_expect(UncondTilt(k,F,h))-poly_expect(UncondTilt(k,F,-h)))/(2*h)
        vals.append(d)
        if i in (0,5,6,11,12,17):
            h=.0003
            dd=(poly_expect(UncondTilt(k,F,h))-poly_expect(UncondTilt(k,F,-h)))/(2*h)
            checks.append(float(np.max(abs(dd-d))))
        print(i,k,d,time.time()-start,flush=True)
    vals=np.array(vals);vt=vals[:,-1]
    rows=[]
    for seed in (202612270522,202612270523):
        V=np.load(here/f'cont_signal_{seed}.npz')['values'];camp=camera(seed)
        X=feature(camp,wh);proj=X@vt;rv=V[:,-1]-proj
        rows.append(dict(seed=seed,old_square=float(np.mean(V[:,-1]**2)),quad_square=float(np.mean(proj**2)),filtered_square=float(np.mean(rv**2)),filtered_SE=float(np.std(rv**2,ddof=1)/np.sqrt(len(rv))),cross=float(np.mean(proj*rv))))
    out=dict(scope='physical stationarity forbids all rank2 signed components; deterministic Gaussian tilt of ν3 leading polynomial is diagnostic only, not exact physical KL',basis=18,zero=zero.tolist(),gradient_audit=float(abs(ea-g@dr)),tilt_derivative_audit=checks,coefficients=vals.tolist(),quadratic_norm_squared=float(vt@vt),component_norms_squared=np.sum(vals*vals,axis=0).tolist(),rows=rows,elapsed=time.time()-start)
    print(json.dumps(out),flush=True);(here/'stationary_chaos_filter.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
