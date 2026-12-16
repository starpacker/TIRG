"""Initial static Gaussian diagnostic. No true/driven proposals or transitions."""
import os,sys,time
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from itertools import product
from scipy import fft
V=np.array([v for v in product(range(-3,4),repeat=3) if sum(z*z for z in v)<=9])
K=9*(V*V).sum(1)
q=K+2.67
a=1-.001*q
W=q*(1+1/a)
Q=K+1.6
I=tuple(V.T)
i,j=np.triu_indices(len(K))
ids=(V+6)@np.array([169,13,1])
ij=(V[i]+V[j]+6)@np.array([169,13,1])
k=np.minimum(122,np.searchsorted(ids,ij))
i,j,k=[x[(ids[k]==ij)&(K[i]>0)&(K[j]>0)&(K[k]>0)] for x in (i,j,k)]
def co(i,j,k):
    return .01*(K[i]+K[j]-K[k])
coef=co(i,j,k)-(W[k]*co(i,j,k)+W[i]*co(j,k,i)+W[j]*co(k,i,j))/(W[k]+W[i]+W[j])
def D(x):
    Y=coef*x[:,i]*x[:,j]*(1+(i!=j))
    return np.array([np.bincount(k,weights=y.real,minlength=123)+1j*np.bincount(k,weights=y.imag,minlength=123) for y in Y])
def field(r,n):
    t=r.normal(size=(n,123))
    return np.column_stack(((t[:,:61]+1j*t[:,62:])/np.sqrt(2),t[:,61],(t[:,:61][:,::-1]-1j*t[:,62:][:,::-1])/np.sqrt(2)))
def space(x):
    t=np.zeros((len(x),13,13,13),complex)
    t[(slice(None),*I)]=x
    return fft.ifftn(t,axes=(1,2,3),norm='forward').real
def spec(t):return fft.fftn(t,axes=(1,2,3),norm='forward')[(slice(None),*I)]
def inner(x,y):return (x.conj()*y).real.sum(1)
def norm(x):return inner(x,x)
def eval_pair(x,y):
    X=space(x);Y=space(y)
    dx=D(x);dy=D(y)
    G=(1+K)*x+spec(X**3)/6;H=(1+K)*y+spec(Y**3)/6
    f=.01*(2*spec(X*space(K*x))-K*spec(X*X))
    r=x-Q*0
    J=spec((X+2*Y)*(Y-X)**2/6-.0005*Y*Y*space(H))-.001*(1+K)*H
    ell=((Y-X)**3*(X+Y)).mean((1,2,3))/24+.00025*(norm(G)-norm(H))
    alpha=np.exp(np.minimum(ell,0))
    z=y-(1-.001*Q)*x
    U=(X**4).mean((1,2,3))/24
    w=np.exp(.3*norm(x)-U)
    res=G-q*x
    d=dy/a
    A=alpha*inner(f,d)+(1-alpha)*inner(f,dx)
    B=-alpha*inner(dy,res/a+H-q*y)+(ell<0)*alpha*inner(J,d-dx)
    C=2*(ell<0)*alpha*inner(J,dx)
    R=lambda v:np.exp(.5*inner(v,z)-.00025*norm(v))
    R0=R(Q*x-G)
    Rp=R(Q*x-G+f)
    Rm=R(Q*x-G-f)
    assert abs(inner(W*x,dx)).max()<1.e-11
    s=(Rp*(A+B)-Rm*(-A+B))/2
    t=(Rp*(A+B)+Rm*(-A+B))/2
    return np.column_stack([w,norm(dx),A,B,C,s,t,R0*C,s*0+(24*U)**.25,abs(ell),inner(dx,f)])
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 32
    rng=np.random.default_rng(324572242)
    def calc():
        x=field(rng,64)/np.sqrt(Q)
        y=(1-.001*Q)*x+np.sqrt(.002)*field(rng,64)
        return eval_pair(x,y)
    now=time.monotonic()
    Y=np.vstack([calc() for _ in range(n)])
    w=Y[:,0]
    print('time',time.monotonic()-now,'rows',len(w),'norm',w.mean())
    for l,z in zip(['D2','A','B','C','even','odd','R0*C','radius','absell','inner'],Y[:,1:].T):
        m=z@w/w.sum()
        print(l,m,np.sqrt((z-m)**2@w/w.sum()),abs(z).max(),(w*z**2).max())
    print('D coefficient range',coef.min(),coef.max())
