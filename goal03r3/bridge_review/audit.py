"""Independent deterministic tests for bridge. No paths, proposals or saved tables."""
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np
from itertools import combinations,product
from fractions import Fraction as Fr
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'bridge'))
import batch as b
import leg_tail as lt
sys.path.insert(0,str(base/'bridge_tail'))
import tail as ft
import reduce as red
from scipy import fft

# Real orthonormal coordinates in a permuted sine/cosine order.
wave=np.array([p for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9])
K=9*(wave*wave).sum(1)
Q=K+2
L=K+1
h=.001
S=np.eye(123,dtype=complex)
for i in range(61):
    S[i,i]=S[122-i,i]=1/np.sqrt(2)
    S[i,122-i]=1j/np.sqrt(2)
    S[122-i,122-i]=-1j/np.sqrt(2)
Ω=np.flatnonzero(np.isin(K,[9,18,45]))
ridx=tuple(wave.T)
leg=np.array([(i,j,k) for i in np.flatnonzero(K==9) for j in np.flatnonzero(K==18)
              for k in np.flatnonzero(K==45) if not (wave[i]+wave[j]+wave[k]).any()])
assert sorted(map(tuple,leg))==sorted(map(tuple,b.tri))
assert len(leg)==24
for i,j in combinations(range(3),2):
    support=set(map(tuple,leg[:,[i,j]]))
    assert len(support)==24
    assert all((a,122-d) not in support for a,d in support)
def real(x):return np.real(S.conj().T@x)
def phys(x):
    z=np.zeros((17,)*3,complex)
    z[ridx]=x
    return fft.ifftn(z,norm='forward').real
def coeff(x):return fft.fftn(x,norm='forward')[ridx]
def norm2(x):return np.sum(abs(x)**2)
def static(x,y):
    X,Y=phys(x),phys(y)
    D=Y-X
    # Differentiate the real trigonometric polynomial directly.
    F=.02*coeff(sum(phys(3j*k*x)**2 for k in wave.T))
    G=L*x+coeff(X**3)/6
    H=L*y+coeff(Y**3)/6
    ux,uy=np.mean(X**4)/24,np.mean(Y**4)/24
    a=ux-uy+np.mean(D*(X**3+Y**3))/12+h*(norm2(G)-norm2(H))/4
    J=coeff((X+2*Y)*D**2/6-.5*h*Y*Y*phys(H))-h*L*H
    J[~np.isin(K,[9,18,45])]=0
    return ux,uy,a,G,H,F,J
def norm_inf(a):return np.max(abs(a))
def check(name,x,y,eps=1.e-11):
    d=norm_inf(np.asarray(x)-np.asarray(y))
    assert d<eps,(name,d)
    errors[name]=max(d,errors.get(name,0.))
errors={}
def algebra():
    U=[Fr('.975')*(i+Fr('2.67')) for i in (9,18,45)]
    a=[1-i/1000 for i in U]
    beta=[a[(i+1)%3]*a[(i+2)%3] for i in range(3)]
    t=[x**4-y**4 for x,y in zip(a,beta)]
    c=[Fr('-.115'),(Fr('.92')*t[2]+Fr('.115')*t[0])/t[1],Fr('-.92')]
    assert sum(i*j for i,j in zip(t,c))==0
    assert tuple(c)==red.observer.coefficients()
    return tuple(np.array(x,dtype=float) for x in [a,beta,c,U,[(1-y)*1000 for y in beta]])
a,beta,c,U,V=algebra()
def geometry(j,r):
    C=c*a**(3-j)*beta**r
    E=c*beta**(3-j)*a**r
    return C,E
def direct(x,y):
    ux,uy,v,G,H,F,J=static(x,y)
    Z=real(y-(1-h*Q)*x)/np.sqrt(2*h)
    D=np.column_stack([real(Q*x-G),real(F)])*np.sqrt(h/2)
    cs=np.eye(123)+(1+np.sqrt(2/norm2(D)))*(D@D.T)
    # Full 123 by 123 real Gaussian density ratio.
    Z2=Z@np.linalg.solve(cs,Z)
    _,det=np.linalg.slogdet(cs)
    alpha=np.exp(min(0,v))
    j=J if v<0 else np.zeros_like(J)
    A=[];B=[];M=[];R=[]
    for sign in [1,-1,0]:
        drift=-G+sign*F
        r=np.exp((det+Z2-norm2(Z-D@[1,sign]))/2)
        R.append(r)
        d=np.zeros((24,3),complex);g=np.zeros_like(d)
        for i in range(3):
            p,k,l=np.roll(leg,-i,1).T
            d[:,i]=U[i]*x[p]+alpha*(drift[p]+j[p])
            g[:,i]=V[i]*x[k]*x[l]+alpha*(drift[k]*x[l]+drift[l]*x[k]+h*drift[k]*drift[l]
               +(j[k]*(x[l]+h*drift[l]+y[l])+j[l]*(x[k]+h*drift[k]+y[k]))/2)
        val=[]
        for t in range(4):
            C,E=geometry(t,t)
            X=x[leg]
            f=0.
            for i in range(3):
                k,l=(i+1)%3,(i+2)%3
                f+=np.real(C[i]*d[:,i]*X[:,k]*X[:,l]-E[i]*X[:,i]*g[:,i]).mean()
            val.append(f-sign*.0026)
        M.append(np.array(val)*r)
        A.append(d*r);B.append(g*r)
    m=np.array([(M[0]+M[1])/2,(M[0]-M[1])/2])
    return m,np.array(A),np.array(B),np.array(R)
def geometry_test(x,d,g,j,r):
    # Differentiate in real sine and cosine coordinates, columns of S.
    C,E=geometry(j,r)
    grad=np.zeros(42)
    hes=np.zeros((42,42))
    for i in range(3):
        p,k,l=np.roll(leg,-i,1).T
        Bp,Bk,Bl=(S[z][:,Ω] for z in [p,k,l])
        term=C[i]*d[:,i,None]*(x[k,None]*Bl+x[l,None]*Bk)-E[i]*g[:,i,None]*Bp
        grad+=term.real.mean(0)
        one=Bk.T@(C[i]*d[:,i,None]*Bl)/24
        hes+=(one+one.T).real
    check('Hessian sparse HS',norm2(hes),(C**2@(abs(d)**2).mean(0))/12)
    check('Hessian trace',np.trace(hes),0)
    assert np.linalg.norm(hes,2)<=np.linalg.norm(hes)/np.sqrt(3)+1e-14
    reference=(b.two(x[b.tri],d[order]*C)-E*g[order]).ravel()@b.P
    check('real gradient orientation',grad,real(full(np.conj(reference)))[Ω])
    return grad
order=[np.where((leg==z).all(1))[0][0] for z in b.tri]
def full(z):
    a=np.zeros(123,complex);a[Ω]=z
    return a
def recompute(x,views):
    m,d,g,R=map(np.array,zip(*views))
    out=[m[:,1].mean()]
    pairs=list(combinations(range(4),2))
    out.extend([np.mean([m[i,l]@m[j,l]/4 for i,j in pairs]) for l in [0,1]])
    def norms(z):
        u=[np.vdot(z[i],z[j]).real for i,j in pairs]
        return np.array([sum(u)/6,(u[0]*u[5]+u[1]*u[4]+u[2]*u[3])/3])
    for f in (d,g):
        block=[norms(f[:,j,:,i]/np.sqrt(24)) for j in (0,2) for i in range(3)]
        out.extend(np.array(block).T.reshape(-1))
    end=np.zeros(2)
    for j in range(4):
        for r in range(j):
            A=[geometry_test(x,d[k,0],g[k,0],j,r) for k in range(4)]
            end+=norms(A)*(3-r)/14
    return np.array([*out,*end])
def fields(t):
    # A deterministic analytic trigonometric input, no random vectors.
    z=np.arange(123)+.25
    return S@((np.sin((z+t)*(.6+t/31))+.6*np.cos(z*z*.047+t))/np.sqrt(Q))
def run():
    tmp,fn=b.force.prepare()
    x=np.vstack([fields(i)*(.55+.07*i) for i in range(8)])
    args=[];signs=set()
    for v in range(4):
        y=np.vstack([x[i]*(1+.05*(-1)**(i+v))+.09*fields(11+v+i) for i in range(8)])
        got=fn(x,y)
        test=[static(q,w) for q,w in zip(x,y)]
        for name,z,u in zip(('U','Uy','log gate','G','Gy','drive','J'),got,zip(*test)):
            check(name,z,np.array(u))
        signs.update(np.sign(got[2]))
        check('Gibbs weight',np.exp(.5*b.norm(x)-got[0]),[np.exp(np.mean(phys(t)**2/2-phys(t)**4/24)) for t in x])
        arg=b.leg(x,y,got);args.append(arg)
        if v==0:first=y
        else:first=np.concatenate([first,y])
        raw=[direct(q,w) for q,w in zip(x,y)]
        check('real determinant',b.metric(x,y,got[3],got[5]),[e[3] for e in raw])
        check('odd/even field',arg[0],[e[0] for e in raw])
        for i in (1,2):check('signed legs',arg[i],[e[i][:,order] for e in raw])
        if v==0:store=[[] for _ in x]
        for k,view in enumerate(raw):store[k].append(view)
    assert signs=={-1,1}
    directstat=np.vstack([recompute(z,views) for z,views in zip(x,store)])
    got=b.statistics(x,args)
    assert directstat.shape==(8,29)
    check('all 29 statistics',directstat,got)
    # Evaluate the two radius-zero envelopes at inverted coordinates of a
    # deterministic input pair. Neither physical candidates nor draws enter.
    envelope(x,first[:8],fn)
    print('maximum absolute errors')
    for k,v in errors.items():print(k,format(v,'.6g'))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    del fn
    tmp.cleanup()
def envelope(x,y,fn):
    ux,uy,ell,G,H,F,J=fn(x,y)
    w=np.exp(.5*b.norm(x)-ux)
    nodes=np.array([0.,.125,1.,8.])
    B0=(Q*x-G)*np.sqrt(h/2)
    B1=F*np.sqrt(h/2)
    prop=b.norm(B0)+b.norm(B1)
    root=np.sqrt(prop/2)
    B=(1+root+prop/2)*np.exp(root/(1+root))
    m,d,g=b.leg(x,y,fn(x,y))
    ratio=b.metric(x,y,G,F)
    for i in (0,2):
        z=y-(1-h*Q)*x-h*(Q*x-G+(1-i/2)*F)
        bounds=lt.kernel(x,z,nodes,fn)[:,:,:,0]
        q=d[:,i]/ratio[:,i,None,None]
        t=g[:,i]/ratio[:,i,None,None]
        A=[]
        for j in range(4):
            for r in range(j):
                C,E=geometry(j,r)
                proj=(b.two(x[:,b.tri],q*C)-E*t).reshape(len(x),-1)@b.P
                A.append(np.sqrt(b.norm(proj)))
        actual=np.column_stack([np.sqrt((abs(t0)**2).mean(1)).max(-1) for t0 in (q,t)]+[np.max(A,axis=0)])*w[:,None]**.25
        assert (actual<=bounds[:,1]).all() and (B[:,None]*actual<=bounds[:,0]).all()
        if i==0:
            ans=ft.kernel(x,z,nodes,fn)[:,:,0]
            f=(m[:,0]+m[:,1])/ratio[:,0,None]
            n=np.maximum(abs(f),abs(f+.0026)).max(1)
            target=np.column_stack([w*n*n-.005/B**2,w*n-.15/B])
            assert (target<=ans).all()
    print('radius-zero deterministic envelopes OK')
if __name__=='__main__':run()
