"""First and second density controls via a reversible linear operator.
Only static auxiliary Gaussian pairs. Diagnostics, never a population certificate.
"""
import sys,os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
from batch import aux,scalar,norm,force,np,h
K=force.K
q=K+2.67010586735269
a=np.sqrt(1-2*h*q)
v=np.full(123,2*h)
lam=.94
T=np.array([0,1,4,8,16,24,32,40,48,56,63])
def setup():
    i,j,p,k,r=force.tables[1].T
    f=(k>=0)&(r!=0)
    i,j,k,r=[z[f] for z in (i,j,k,r)]
    assert np.all((force.wave[i]+force.wave[j])==force.wave[k])
    mul=(1+(i!=j))
    ar=a[i]*a[j]*a[k]
    f=(.01*h*q[k]*mul*r*a[i]*a[j])/(1-ar)
    d=1-lam*(1-ar)
    c=np.sum(.02*K/q)
    def coeff(T):
        x=1-lam*(1-a[61])
        L=c*(h*q[61]/(1-a[61]))*(1-x**T)
        W=(1-d[:,None]**T)*f[:,None]
        # cubic Wick projection, zero momentum forces third leg 0 for a contraction
        sub=(k==61)/q[i]
        return W,L-sub@W,L
    C,D,L=coeff(np.r_[T,T+1])
    groups={}
    for p,w in zip(zip(i,j,122-k),C):
        key=tuple(sorted(p))
        groups[key]=groups.get(key,0)+w
    z=L**2/q[61]
    for (u,t,r),w in groups.items():
        assert not u==t==r
        z+=(1+(u==t or t==r))*w**2/(q[u]*q[t]*q[r])
    return i,j,k,C,D,z
i,j,k,C,D,z=setup()
def score(x):
    return x[:,61,None].real*D+((x[:,i]*x[:,j])*x[:,k].conj()).real@C
def gaussian(r,x,y):
    # d Q_0(x,.) / d AR(x,.)
    b0=y-a*x
    b1=y-x+h*r
    return np.exp(.5*(np.log(v/(2*h)).sum()+norm(b0/np.sqrt(v))-norm(b1/np.sqrt(2*h))))
def signed(s,f,t,e):
    p=scalar(s,f)/2
    r=np.exp(-h*norm(f)/4)[:,None]
    d=np.sinh(p)[:,None];c=np.cosh(p)[:,None]
    return r*(d*e+c*t),r*(c*e+d*t)
def moments(x,y,fn,xx):
    u,uy,log,G,Y,F,J=fn(x,y)
    H=fn(y,x)[5]
    yy=score(y)[:,:len(T)]
    X,Xp=np.split(xx,2,1)
    za,zb=np.split(z,2)
    dX=Xp-X
    e=1+.5*(X*X-za)
    ey=1+.5*(yy*yy-za)
    A=gaussian(G,x,y)*np.exp(np.minimum(log,0))
    L1=scalar((x-a*y)*h/v,H)-scalar((y-a*x)*h/v,F)
    control=lam*(yy-X+L1[:,None])
    px,mx=signed(y-x+h*G,F,X,e)
    py,my=signed(x-y+h*Y,H,yy,ey)
    odd=A[:,None]*(py-px)-control
    even=A[:,None]*(my-mx)-X*control-.5*dX*dX+.5*(zb-za)
    # even includes trial normalization mismatch; separate from centered residual
    return np.stack((odd,even),1)
def one(fn,rng,m,copies):
    x=aux(rng,m)/np.sqrt(q)
    ux,_,_,G,_,F,_=fn(x,x)
    w=np.exp(.5*(q[61]-1)*norm(x)-ux)
    X=score(x)
    first=second=0
    for u in range(copies):
        e=np.sqrt(v)*aux(rng,m)
        zz=(moments(x,a*x+e,fn,X)+moments(x,a*x-e,fn,X))/2
        first+=zz
        second+=zz*zz
    return w,X[:,:len(T)],first/copies,(first*first-second)/(copies*(copies-1)),x[:,61].real
def run(n,copies):
    tmp,fn=force.prepare()
    rng=np.random.default_rng(410219778)
    blocks=[one(fn,rng,128,copies) for _ in range(n)]
    w,X,m,V,x=[np.concatenate(g) for g in zip(*blocks)]
    w/=w.sum()
    print('static centers, auxiliary copies',len(X),copies)
    print('t',T)
    print('gamma norm',np.sqrt(z[:len(T)]))
    print('pi norm',np.sqrt(w@(X**2)))
    print('zero mean',w@(x[:,None]*X))
    for j in range(2):
        avg=w@m[:,j];mean=avg if j==1 else avg*0
        sq=w@V[:,j]-mean**2
        std=np.sqrt((w*w)@((V[:,j]-2*m[:,j]*mean+mean**2-sq)**2))
        print('odd' if j==0 else 'even','raw mean',avg)
        print('est sq',sq)
        print('rough se',std)
        print('rms',np.sqrt(np.maximum(0,sq)))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
