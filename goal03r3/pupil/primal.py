"""Static primal price and two-replica product, in micro units."""
from tilt import *
from primary import means
with np.load(here.parent/'adjoint/beta.npz') as file:
    beta,b=file['beta'],file['b']
le,lo=np.sqrt(beta@np.load(base/'forms.npz')['LO']**2-(b@np.load(base/'forms.npz')['LO'])**2)
def primary(env,data,terms):
    # Exact 3 signs, with true derivative and rank-one weights.
    d=data[:,:,0].real
    f1=d[:,3]
    r,s,ell,L=d[:,5:9].T
    T=np.minimum(1,np.sqrt(cost/(.00025*f1)))
    V=np.stack((T,-T,np.zeros_like(T)),1)
    H=means(d,T)
    p=d[:,10,None]+V*(d[:,11,None]+V*d[:,12,None])
    J=(ell<0)[:,None]*(d[:,13,None]+V*d[:,14,None])
    C=(np.exp(1j*L[:,None]*u)@gate.coef).real
    al=np.exp(np.minimum(0,ell))
    delta=1+8*.0005*f1
    R=np.sqrt(delta)*np.exp(-4*s*s/delta)
    lin=V*s[:,None]
    total=lin-.00025*V*V*f1[:,None]
    M=R[:,None]*np.exp(total)
    lo=p*(H+M*(al-C)[:,None])+M*(J*al[:,None])
    # S is the remainder coefficient of the higher-order response
    S=M*al[:,None]-lam*R[:,None]*(1+lin)
    def decomp(H):
        return np.stack(((H[:,0]+H[:,1])*.5,(H[:,0]-H[:,1])*.5,(H[:,0]+H[:,1])*.5-H[:,2]),1)
    U,Z,grad,active=[x[:,0].real for x in env.products(terms)]
    se,so,s0=decomp(S).transpose()
    z=decomp(lo)[:,:,None]*env.LO
    h0=U+lam*grad
    z[:,0]+=h0[:,0]+T[:,None]*lam*h*active[:,1]+se[:,None]*Z[:,0]+so[:,None]*Z[:,1]
    z[:,1]+=h0[:,1]+T[:,None]*lam*h*active[:,0]+se[:,None]*Z[:,1]+so[:,None]*Z[:,0]
    z[:,2]+=T[:,None]*lam*h*active[:,1]+s0[:,None]*Z[:,0]+so[:,None]*Z[:,1]
    return z

def weight(x,D):
    d=D[:,:,0].real
    return np.exp(.5*d[:,1]-d[:,0])
def one(env,x):
    data,terms,G=env.jet(x)
    return weight(x,data),primary(env,data,terms)*1e6
def measure(u,v):
    a=u[:,:2];c=v[:,:2]
    main=(a*c*beta).sum(2)
    return np.column_stack([main-(a*b).sum(2)*(c*b).sum(2),main])
def main(env,rng,n):
    x=draw(rng,n)
    w,u=one(env,x)
    x[:,123:]=draw(rng,n)[:,123:]
    _,v=one(env,x)
    d=weak.density(x[:,:123])
    def signed(z):return (z[:,2]+(d*z[:,:2]).sum(1)).sum(1)
    p=(signed(u)+signed(v))/2
    return np.column_stack([w,p,measure(u,v),measure(u,u),signed(u),u[:,2].sum(1)])
def trial(n):
    env=Pupil()
    rng=np.random.default_rng(93868932)
    start=time.perf_counter()
    rows=np.vstack([main(env,rng,128) for _ in range(n)])
    print('n sec',len(rows),time.perf_counter()-start)
    w=rows[:,0]
    print('Z',np.mean(w))
    for c in (rows[:,1:].T*w)/np.mean(w):print('mean se min max',c.mean(),c.std()/np.sqrt(len(w)),c.min(),c.max())
    np.savez_compressed(here/'sample.npz',rows=rows)
if __name__=='__main__':trial(int(sys.argv[1]))
