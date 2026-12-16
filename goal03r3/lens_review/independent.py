"""Deterministic, single-CPU algebra checks. No physical proposals or paths."""
import itertools as it, sys,os
from pathlib import Path
for v in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
import numpy as np
home=Path(__file__).resolve().parent.parent/'lens'
sys.path.insert(0,str(home))
import primary as driver
h=.001
lam=.94
wave=np.array([p for p in it.product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9])
K=9*np.sum(wave**2,axis=1)
q=K+2.67010586735269
a=np.sqrt(1-2*h*q)
axes=tuple((wave%13).T)
shell=K==9
n=123
assert np.array_equal(K,driver.K) and np.array_equal(wave,driver.force.wave)
def field(x):
    z=np.zeros((13,13,13),complex)
    z[axes]=x
    return np.fft.ifftn(z,norm='forward')
def spec(z):
    return np.fft.fftn(z,norm='forward')[axes]
def dot(x,y):
    return x@y[::-1]
def real(v):
    return np.r_[v[61].real,np.sqrt(2)*v[:61].real,np.sqrt(2)*v[:61].imag]
def test_point(r,scale):
    j=np.arange(n)
    x=np.sin((r+.4)*j+.2)*1.4+.31*np.cos(.61*j+r)
    z=np.cos((r+.8)*j+.1)*1.61-.27*np.sin(1.22*j+3*r)
    def fourier(t):
        p=(t[:61]+1j*t[62:])/np.sqrt(2)
        return np.r_[p,t[61],p[::-1].conj()]
    return np.ascontiguousarray(np.r_[scale*fourier(x)/np.sqrt(q),fourier(z),np.sin(1.7*r),np.cos(2.1*r)])
def reference(v):
    x,z,eps=v[:123],v[123:246],v[246:]
    X=field(x)
    U=np.mean(X**4)/24
    G=(K+1)*x+spec(X**3)/6
    F=.02*spec(sum(field(3j*p*x)**2 for p in wave.T))
    D=(1-a)/h*x-G
    y=a*x+np.sqrt(2*h)*z+.004*(D*eps[0]+F*eps[1])
    Y=field(y)
    H=(K+1)*y+spec(Y**3)/6
    def energy(x,X):
        return dot((K+1)*x,x)/2+np.mean(X**4)/24
    d=y-x
    u=x-h*G
    J=G-H+(K+1)*(d-h*H)+spec(Y**2*field(d-h*H))/2
    ell=energy(x,X)-energy(y,Y)+(dot(d+h*G,d+h*G)-dot(-d+h*H,-d+h*H))/(4*h)
    L=h*(dot(q*x,q*x)-dot(q*y,q*y))/4
    vals=[U,dot(x,x),dot(D,D),dot(F,F),dot(D,F),dot(y-a*x,D)/2,dot(y-a*x,F)/2,ell,L,ell-L]
    p=lambda w:(dot(w[shell],w[shell])-dot(x[shell],x[shell]))/6+2*h
    jp=lambda w:h*dot(J[shell],(w+y)[shell])/6
    vals.extend([p(u),(p(u+h*F)-p(u-h*F))/2,(p(u+h*F)+p(u-h*F))/2-p(u),jp(u),jp(u+h*F)-jp(u)])
    for c,b in [(x,x),(u,u),(u,2*h*F),(h*F,h*F)]:
        vals.extend(dot(c[K==k],b[K==k]) for k in [*np.unique(K),1000])
    return np.array(vals),x,y,G,F,D,J,H
def orbit(env):
    ar=np.load(home/'forms.npz')
    pairs=ar['pairs']
    word=np.column_stack([pairs[:,0]//124,pairs[:,0]%124,pairs[:,1]//124,pairs[:,1]%124])
    cut=ar['cut']
    degree=ar['d']
    words=[word[cut[i]:cut[i+1]] for i in env.index]
    w=np.concatenate(words)
    # Accumulate via contiguous group sums rather than the deployed pair contraction.
    sizes=np.array(list(map(len,words)))
    starts=np.cumsum(np.r_[0,sizes[:-1]])
    W=ar['W'][env.index]
    assert not np.any(W[:,0][env.index!=ar['obs'][0]])
    assert W[:,0][env.index==ar['obs'][0]][0]==1.
    LO=W[env.index==ar['obs'][0],:-1][0]
    Z=W[:,:-1].copy()
    Z[env.index==ar['obs'][0]]=0
    fac=np.prod(np.r_[a,1.][w[starts]],axis=1)
    mask=degree[env.index]%2
    for p in words:
        assert np.all(np.r_[wave,np.zeros((1,3))][p].sum(1)==0)
        assert np.allclose(np.prod(np.r_[a,1.][p],axis=1),np.prod(np.r_[a,1.][p[0]]))
    assert env.n==276 and np.all(np.bincount(degree[env.index])==[1,1,10,54,210])
    # Explicit one- and two-pair Wick subtraction in real Fourier isometry.
    cov=lambda i,j:(w[:,i]+w[:,j]==122)/np.r_[q,1.][w[:,i]]
    def wick(x):
        x=np.r_[x,1][w]
        ans=np.prod(x,axis=1)
        for i,j in it.combinations(range(4),2):
            b,c=sorted(set(range(4))-{i,j})
            ans-=cov(i,j)*x[:,b]*x[:,c]
        for i in (1,2,3):
            j,k=sorted({1,2,3}-{i})
            ans+=cov(0,i)*cov(j,k)
        return np.add.reduceat(ans,starts)/sizes
    def derivative(x,d):
        # Exact derivative of the polynomial up to degree four.
        d=d/64
        return (8*(wick(x+d/2)-wick(x-d/2))-wick(x+d)+wick(x-d))*64/6
    def products(x,y,D,F):
        v=wick(x)
        basis=v@(W[:,:-1]-W[:,1:])
        basis[15]-=v@W[:,0]
        core=[(v,W[:,:-1]-W[:,1:]),(wick(y)-v,Z),(derivative(x,D/a),fac[:,None]*Z),(derivative(x,F/a),fac[:,None]*Z)]
        output=[]
        for xx,coef in core:
            output.append(np.array([(xx*(mask==j))@coef for j in (0,1)]))
        output[0][0,15]-=v@W[:,0]
        output[0]+=lam*np.array([((fac-1)*v*(mask==j))@Z for j in (0,1)])
        return np.stack(output)
    return products,LO
def maxerr(name,x,y,tol):
    val=np.max(np.abs(np.array(x)-np.array(y)))
    print(name,'%.5g'%val)
    assert val<tol
def conditional(v,ref,products,lo):
    sig,x,y,G,F,D,J,H=ref
    ell=sig[7].real
    alpha=np.exp(min(0,ell))
    t=min(1,np.sqrt(.9/64/(h/4*dot(F,F).real)))
    z=real(y-a*x)/np.sqrt(2*h)
    B=np.column_stack([real(D),real(F)])*np.sqrt(h/2)
    cov=np.eye(123)+16*B@B.T
    c=z@np.linalg.solve(cov,z)+np.linalg.slogdet(cov)[1]
    R=np.exp((c-z@z)/2)
    u=driver.gate.omega
    coef=driver.gate.coef
    L=h*(dot(q*x,q*x)-dot(q*y,q*y)).real/4
    C=np.real(np.exp(1j*L*u)@coef)
    raw=products(x,y,D,F).real
    even=[];odd=[]
    for g in (t,-t,0.):
        m=x+h*(g*F-G)
        d=real(m-a*x)/np.sqrt(2*h)
        M=np.exp((c-(z-d)@(z-d))/2)
        arg=-1j*h/4*q[:,None]**2*u
        mean=np.exp(-np.sum(arg*(x*np.conj(x))[:,None],0))
        trans=np.exp(arg*(m*np.conj(m))[:,None]/(1-4*h*arg))/np.sqrt(1-4*h*arg)
        power=(dot(m[shell],m[shell])-dot(x[shell],x[shell])).real/6+2*h
        jj=h*dot(J[shell],(m+y)[shell]).real/6 if ell<0 else 0.
        lower=power*np.real((mean*np.prod(trans,0))@coef)+M*((alpha-C)*power+alpha*jj)
        S=alpha*M-lam*R*(1+z@d)
        price=raw[0]+lam*h*(raw[2]+g*raw[3])+S*raw[1]
        price[0]+=lower*lo
        even.append(price[0]);odd.append(price[1])
    # The odd part changes sign when the field is reflected.
    v1=even[0]+odd[0];v2=even[1]-odd[1]
    return np.array([.5*(v1+v2),.5*(v1-v2),.5*(v1+v2)-even[2]])
def score(x):
    # Ordered, cyclic Wick symmetrization. Sum all ordered triples independently.
    H={tuple(k):j for j,k in enumerate(wave)}
    p=np.array([(i,j,H[tuple(-v-w)]) for i,v in enumerate(wave) for j,w in enumerate(wave) if tuple(-v-w) in H])
    i,j,k=p.T
    cyc=lambda i,j,k:q[k]*(K[i]+K[j]-K[k])*a[i]*a[j]
    C=(cyc(i,j,k)+cyc(j,k,i)+cyc(k,i,j))*h/300.
    fac=1-lam+lam*np.prod(a[p],axis=1)
    lin=np.sum(.02*K/q)*h*q[61]
    U=x[i]*x[j]*x[k]
    U-=3*x[61]*(i+j==122)/q[i]
    d=0.;b=0.
    ans=[]
    for n in range(64):
        S=(U@d).real if n else 0.
        S+=b*x[61].real
        z=b*b/q[61]+6*np.sum(d*d/np.prod(q[p],axis=1))
        ans.append([.5*(S*S-z),S])
        d=fac*d+lam*C
        b=(1-lam+lam*a[61])*b+lam*lin
    return np.array(ans[::-1]).T
def check():
    env=driver.Engine()
    products,lo=orbit(env)
    Z=np.ascontiguousarray(np.array([test_point(j,t) for j,t in enumerate([.75,1.,1.2,1.7,1.98,2.15],start=1)]))
    refs=list(map(reference,Z))
    print('ell',np.round([v[0][7].real for v in refs],5))
    print('64A',np.round([.016*dot(v[4],v[4]).real for v in refs],5))
    data,terms=env.jet(Z)
    maxerr('FFT vs 55 slots',data[:,:,0],[r[0] for r in refs],2e-10)
    expected=[products(r[1],r[2],r[5],r[4]) for r in refs]
    maxerr('Wick vs products',np.stack(env.products(terms),axis=1)[:,:,0],expected,1e-11)
    direct=[conditional(z,r,products,lo) for z,r in zip(Z,refs)]
    maxerr('64-step primary',driver.primary(env,data,terms),direct,1e-11)
    maxerr('64-step preheat',driver.powers(env,Z),[score(z[:123]) for z in Z],1e-11)
    # Holomorphic polynomial reconstruction. 32 roots resolve all degrees <=24.
    mu=Z[1];v=(Z[0]+1j*Z[2])/np.sqrt(2)
    data,terms=env.jet(mu[None,:],v[None,:])
    angles=np.exp(2j*np.pi*np.arange(32)/32)
    refs=[reference(mu+z*v) for z in angles]
    co=lambda x:np.fft.fft(x,axis=0)/32
    maxerr('complex jet 55',co([r[0] for r in refs])[:25].T,data[0],1e-10)
    expected=co([products(r[1],r[2],r[5],r[4]) for r in refs])
    for j,val in enumerate(env.products(terms)):
        maxerr('complex Wick jet '+str(j),expected[:val.shape[1],j],val[0],1e-10)
if __name__=='__main__':check()
