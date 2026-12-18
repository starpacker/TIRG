"""Reverse joint contraction at one fixed auxiliary centre, lag zero only."""
import os,sys,time,math,hashlib
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'goal03r3/weighted'))
import mixed
from mixed import np,b
from batch import h,q,aux,pair,two,tri,norm,cs,es
s=math.sqrt(2*h)
idx=[0,2,5]
C,E=cs[idx],es[idx]
cap=8
D=.55
limit=4.0
def weights(x):
    return mixed.density(x).transpose(1,0,2)[:,:,::-1]
def central(p,W,we):
    e,o=we
    wp=np.clip(1+e+o,-8,8)
    wm=np.clip(1+e-o,-8,8)
    a,d=[u.reshape(len(e),4,4).mean(1) for u in ((wp+wm)/2,(wp-wm)/2)]
    return -W*(a*p[:,1]+d*p[:,0]).mean(1)
def make(rng,z,G,F):
    n=len(z)
    e,f,l=b.metric(z,None,G,F)
    u,v=rng.normal(size=(2,n))*np.sqrt(l)
    return (1-h*q)*z+s*(aux(rng,n)+u[:,None]*e+v[:,None]*f)
def wr(x,y,G,F,we):
    n=len(x)
    t=np.minimum(1,np.sqrt(D/(.016*norm(F))))[:,None]*F
    v=x-h*G
    log=.5*b.scalar(t,y-v)-h/4*norm(t)
    assert log.shape==(n,)
    e,o=we
    r=(1+e+o).reshape(n,4,4)[:,:,:3]
    return np.clip(r*np.exp(log)[:,None,None],-cap,cap).mean(1)
def ell(X,Z,d,g):
    m=pair(X,X)[:,:,None,:]-b.b*pair(Z,Z)[:,:,None,:]
    t=X[:,:,None,:]-b.a*Z[:,:,None,:]
    return (C*m*d[:,:,None,:]-E*t*g[:,:,None,:]).real.sum(-1).mean(1)
def run(rng,op,n):
    z=aux(rng,n)/np.sqrt(q)
    U,_,_,G,_,F,_=op(z,z)
    W=np.exp(.5*norm(z)-U)
    u=make(rng,z,G,F)
    out=op(z,u)
    p,d,g=b.leg(z,u,out)
    we=weights(z)
    t=central(p,W,we)
    d,g=d[:,0],g[:,0]
    m0=abs(out[2])
    y=make(rng,z,G,F)
    raw=op(y,z)
    margin=np.minimum(m0,abs(raw[2]))
    A=np.exp(np.minimum(0,-raw[2]))[:,None]
    R=b.metric(z,y,G,F)[:,2]
    X,Z=y[:,tri],z[:,tri]
    accept=ell(X,Z,d,g)
    reject=ell(Z,Z,d,g)
    v=W*R*(A*wr(y,z,raw[3],raw[5],weights(y))*accept+(1-A)*wr(z,y,G,F,we)*reject).sum(1)/4
    return t,-v,margin,(W,G,F,d,g,Z,reject,z)
def scales(data):
    W,G,F,d,g,Z,rej,z=data
    n=len(Z)
    Y=Z-h*G[:,tri]
    mean=ell(Y,Z,d,g)
    T=b.two(Y[:,None],d[:,None]*C[:,None,:])-E[:,None,:]*g[:,None]
    grad=T.reshape(n,3,72)@b.P
    A=np.sqrt((abs(grad)**2).sum(2))
    H=np.sqrt(((abs(d)**2).mean(1)[:,None,:]*C**2).sum(2)/12)
    r=np.sqrt(np.maximum(.00025*(norm(q*z-G)+norm(F)),5.e-101))
    B=(1+r+r*r)*np.exp(r/(1+r))
    v=np.maximum(abs(mean),abs(rej))
    bound=cap*B*W/4*(v+9*s*A+.16*H).sum(1)
    raw=cap*W/4*(v+.8*s*A+.001415*H).sum(1)
    return bound,raw
if __name__=='__main__':
    rng=np.random.default_rng(938475823)
    tmp,op=b.force.prepare()
    start=time.perf_counter()
    rows=[]
    for i in range(32):
        t,v,m,data=run(rng,op,128)
        W=data[0][:,None]
        bound,raw=scales(data)
        rows.append(np.column_stack([t,v,m,bound,raw,raw*(bound>3),raw*(bound>4)]))
    V=np.vstack(rows)
    print('sec',time.perf_counter()-start)
    print('primary lag margin bound raw over3 over4')
    for r in [np.mean(V,0),np.std(V,0),np.min(V,0),np.max(V,0),np.quantile(V,.99,0)]:print(r)
