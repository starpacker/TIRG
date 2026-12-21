"""Pricing screen, all static moments are from prior receipts."""
from pathlib import Path
from fractions import Fraction as F
import sys,os,math,json
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mh_visible'))
sys.path.insert(0,str(here.parent/'density_mh_prepcheck'))
import support
from tune import E,C,K,Q,AL,P,D,ce,se,np
from scipy.optimize import minimize_scalar
L,R,G,C1=map(float,support.inputs('B',True))
B=.0001751
def supportcost(v,h,k=4.):
    a=C/(1-C/v);b=C/(1-C/h)
    def obj(u):
        x=a*u;y=b*(1-u)
        z=math.sqrt(G*(x+y)) if x*G<=C1*(x+y) else math.sqrt(C1*x)+math.sqrt((G-C1)*y)
        return -(math.sqrt(x*L)+math.sqrt(y*R)+math.sqrt(B*(x/(1+k)+y))+z)**2*1e6
    return -minimize_scalar(obj,bounds=(0,1),method='bounded').fun
def raw4(arm):
    data=json.loads((here.parent/'density_mh_visible/checked.json').read_bytes())[arm]['gaussian']
    a,b,c,d=[float(F(data[str(i)]))*1e4**i for i in range(1,5)]
    # polynomial minimizing residual
    A=(c-b*a)/(b-a*a)
    B=A*a-b
    m2=d-A*c+B*b
    def tail(v):
        t=1e4*v
        y=(4*t+A+np.sqrt((4*t+A)**2-12*(2*A*t-B)))/6
        return 2.74e-4*m2*(y-t)/(y*y-A*y+B)**2
    return tail
grid=np.arange(30,501,1)*1e-5
charges=np.maximum(raw4('A')(grid),raw4('B')(grid))
def prices(cap,limits,gv,gb,gap=5.e-7):
    mat=np.zeros((64,2,2))
    mat[:,0,0],mat[:,1,1]=ce[cap[:,0]-20],ce[cap[:,1]-20]
    mat[:,0,1],mat[:,1,0]=se[cap[:,0]-20],se[cap[:,1]-20]
    a,b=mat[:,0,0],mat[:,0,1]
    c,d=mat[:,1,0],mat[:,1,1]
    end=np.array([1,0])
    for j in range(63,47,-1):
        end=mat[j]@end
        end[1]+=(gv/gb-1)*grid[limits[j-48]]
    end=end-np.array([1.,0.])
    r=np.broadcast_to(np.sqrt(E/48),(48,2))
    grad=np.zeros_like(r)
    y=np.zeros((65,2))
    for _ in range(300):
        for j in range(48):
            s,t=y[j]
            y[j+1]=(r[j,0]+(a[j]*s+c[j]*t)**.5)**2,(r[j,1]+(b[j]*s+d[j]*t)**.5)**2
        u,q=y[48,0]**.5,(y[48]@end)**.5
        ga=C*(1+AL/u)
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
    base=C*(AL+u)**2+gb*q*q+rem
    for j in range(48,64):y[j+1]=mat[j].T@y[j]
    w=np.array([gb,0.])
    m=np.zeros((48,2))
    nextlim=limits.copy();sched=cap.copy();tax=np.zeros_like(cap,dtype=float)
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
            der=s*se[-1]+t*ce[-1]
            cf=P*der/32
            if j>=48 and i==1:
                h=limits[j-48]
                p=u0[cap[j,i]-20]+(gv-gb)*grid
                adj=(gv-gb)*charges+cf[cap[j,i]-20]
                nextlim[j-48]=np.argmin(p*y[j,i]+Q[j,i]*adj/p**2)
                u0=u0+(gv-gb)*grid[h];cf=cf+(gv-gb)*charges[h]
                z[i]+=(gv-gb)*grid[h]
            f=Q[j,i]*cf/(u0*u0)
            tax[j,i]=f[cap[j,i]-20]
            sched[j,i]=20+np.argmin(u0*y[j,i]+f)
        w=z
    return base+tax.sum(),tax,sched,m,u,q,nextlim
def solve(gv,gb,detail=True):
    cap=np.full((64,2),28);cap[0,:]=55;cap[48:,0]=36
    limits=np.full(16,50)
    best=1.e9
    for it in range(6):
        r=prices(cap,limits,gv,gb)
        j,tax,sched,m,u,q,nl=r
        if detail:print(gv,gb,it,j,tax[:48].sum(0),tax[48:].sum(0),flush=True)
        if j<best:best=j;opt=cap.copy();lim=limits.copy();res=r
        if (cap==sched).all() and (nl==limits).all():break
        cap=sched;limits=nl
    j,tax,sched,m,u,q,nl=res
    if detail:print('best',best,'cap',opt.T.tolist())
    return dict(visible=round(gv*100),complement=round(gb*100),qlimit=(lim+30).tolist(),u=round(1e8*u),q=round(1e8*q),m=np.rint(m*1e8).astype(int).tolist(),cap=opt.tolist())
if __name__=='__main__':
    trials=[]
    for gv,gb in [(8.,3.),(9.,3.),(9.,3.4),(10.,2.8),(10.,3.1),(10.,3.5),(11.,3.),(12.,3.2)]:
        z=solve(gv,gb,False)
        trials.append(z)
        t=prices(np.array(z['cap']),np.array(z['qlimit'])-30,gv,gb)[0]
        print(gv,gb,t,supportcost(gv,gb)+t,flush=True)
    if '--save' in sys.argv:
        target=here/'trials.json'
        if target.exists():assert json.loads(target.read_text())==trials
        else:
            with target.open('x')as f:json.dump(trials,f)
