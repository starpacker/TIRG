"""Optional deterministic floating proposal. Verification reads only trials.json."""
from pathlib import Path
import json,sys,math,os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
raw=here.parents[1]/'goal03r4_next/a_lower/cone/force.tsv'
E=np.array([.697628544,3.141107333])
P=np.array([int(x.split()[2])/1.e60 for x in raw.read_text().splitlines()[1:37]])
P[-1]=0.
X=1/(1-math.exp(-1.37)); C=.5*math.cosh(.3)*X;K=(math.exp(.3)-math.exp(-1.37))*X
D=np.arange(20,56)*.01
se=np.sinh(D/32);ce=np.cosh(D/32)
z=np.arange(64,0,-1)*(.55/32)
amax=1000*K
Q=np.zeros((64,2))
Q[:,1]=np.array([.5*math.erf(math.sqrt(v/2)) for v in z])**2*amax**2/4
for i in range(48,64):
    t=z[i]
    a=math.acosh(math.exp(.5*t))/math.sqrt(t)
    Q[i,0]=(.5*(2*math.erf(a/math.sqrt(2))-math.erf((a-math.sqrt(t))/math.sqrt(2))-math.erf((a+math.sqrt(t))/math.sqrt(2))))**2*amax**2/4
AL=math.sqrt(8.548457)
Q[:48,0]=1.e6/4
def prices(cap,beta,detail=False,gap=5.e-7):
    mat=np.zeros((64,2,2))
    mat[:,0,0],mat[:,1,1]=ce[cap[:,0]-20],ce[cap[:,1]-20]
    mat[:,0,1],mat[:,1,0]=se[cap[:,0]-20],se[cap[:,1]-20]
    a,b=mat[:,0,0],mat[:,0,1]
    c,d=mat[:,1,0],mat[:,1,1]
    end=np.array([1,0])
    for l in mat[48:][::-1]:end=l@end
    end=end-np.array([1.,0.])
    r=np.broadcast_to(np.sqrt(E/48),(48,2))
    grad=np.zeros_like(r)
    y=np.zeros((65,2))
    for _ in range(300):
        for j in range(48):
            s,t=y[j]
            y[j+1]=(r[j,0]+(a[j]*s+c[j]*t)**.5)**2,(r[j,1]+(b[j]*s+d[j]*t)**.5)**2
        u,q=y[48,0]**.5,(y[48]@end)**.5
        ga=C*(1+AL/u);gb=C*(1+beta/q)
        ea,eb=ga+gb*end[0],gb*end[1]
        for j in range(47,-1,-1):
            s,t=y[j]
            f=ea*y[j+1,0]**.5
            g=eb*y[j+1,1]**.5
            grad[j]=f/r[j,0],g/r[j,1]
            if j:
                e=f/(a[j]*s+c[j]*t)**.5;o=g/(b[j]*s+d[j]*t)**.5
                ea,eb=a[j]*e+b[j]*o,c[j]*e+d[j]*o
        rem=E@grad.max(0)-(grad*r*r).sum()
        if rem<gap:break
        r=grad*r
        r*=np.sqrt(E/(r*r).sum(axis=0))
    base=C*((AL+u)**2+(beta+q)**2)+rem
    for j in range(48,64):y[j+1]=mat[j].T@y[j]
    w=np.array([gb,0.])
    m=np.zeros((48,2))
    sched=cap.copy();tax=np.zeros_like(cap,dtype=float)
    for j in range(63,0,-1):
        if j==47:w[0]+=ga-gb
        if j<48:
            m[j]=np.sqrt(mat[j].T@y[j])/r[j]
            w=w*(1+1/m[j])
        z=mat[j]@w
        for i in [0,1]:
            s,t=w[i],w[1-i]
            offset=gb if i==0 and j>=48 else 0.
            u0=s*ce+t*se-offset
            # derivative at cap where decreasing, else plain supremum numerator
            der=s*se+t*ce if 2*t*t>=s*(s-offset) else s*se[-1]+t*ce[-1]
            f=P*Q[j,i]*der/(32*u0*u0)
            tax[j,i]=f[cap[j,i]-20]
            sched[j,i]=20+np.argmin(u0*y[j,i]+f)
        w=z
    return base+tax.sum(),tax,sched,m,u,q
def solve(beta,detail=True):
    cap=np.full((64,2),28);cap[0,:]=55;cap[48:,0]=36
    best=1.e9
    for it in range(20):
        r=prices(cap,beta)
        j,tax,sched,m,u,q=r
        if detail:print(beta,it,j,tax[:48].sum(0),tax[48:].sum(0),flush=True)
        if j<best:best=j;opt=cap.copy();res=r
        if (cap==sched).all():break
        cap=sched
    j,tax,sched,m,u,q=res
    if detail:print('best',best,'cap',opt.T.tolist())
    return dict(anchor=round(beta*10),u=round(1e8*u),q=round(1e8*q),m=np.rint(m*1e8).astype(int).tolist(),cap=opt.tolist())
if __name__=='__main__':
    if '--save' in sys.argv:
        trials=[solve(b,False) for b in (18,19,20,21,22,22.5,23,24,25,26)]
        target=here/'trials.json'
        if target.exists():assert trials==json.loads(target.read_text())
        else:
            with target.open('x')as f:json.dump(trials,f,indent=None)
    else:solve(22.5)
