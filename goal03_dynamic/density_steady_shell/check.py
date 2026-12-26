from pilot_shell import *
from core import gcc,table,ct,json
from itertools import product
class Checks:
    def __init__(self):
        self.tab=table(0)
        self.d,self.clean=gcc(here/'check.c')
        self.d.batch.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_double,ct.c_void_p]
        self.d.batch.restype=None
        for op in [self.d.static_controls,self.d.block]:
            op.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
            op.restype=None
    def static(self,z):
        z=np.ascontiguousarray(z,'d')
        y=np.empty((len(z),13))
        x=np.empty((len(z),10))
        self.d.static_controls(self.tab,len(z),z.ctypes.data,x.ctypes.data)
        self.d.block(self.tab,len(z),z.ctypes.data,y.ctypes.data)
        return np.column_stack([y[:,0],(y[:,1:7]**2).sum(1)**2,(y[:,7:]**2).sum(1)**2,x])
    def checked(self,z,r,m,k,tau):
        z=np.ascontiguousarray(z,'d')
        r=np.array(r,'d')
        x=np.empty((len(z),2+22*len(r)))
        self.d.batch(self.tab,len(z),z.ctypes.data,len(r),r.ctypes.data,m,k,tau,x.ctypes.data)
        return x[:,0],x[:,1],x[:,2:].reshape(len(z),len(r),2,11)
def pilot(c,tilt):
    rows=[]
    for i in range(3):
        if tilt:
            z,l=probe.static(i)
        else:
            z=np.random.default_rng([190265,0,i]).normal(size=(8192,123))/np.sqrt(q)
            l=np.ones(len(z))
        rows.append(np.column_stack([l,c.static(z)]))
    u=np.vstack(rows).T
    wt,w=u[:2]
    result=[]
    for L,C in [(160,16),(220,32)]:
        caps=L*np.logaddexp(0.,np.log(C)-w)
        for m,k,rho in [(8,2,0),(6,3,.45),(6,4,.3),(8,2,.10),(8,3,.060),(8,4,.04),(8,4,.02),(8,4,.01)]:
            delta=.03125*u[4]+rho*u[5+3*((m-4)//2)+k-2]
            rec=dict(L=L,C=C,m=m,k=k,rho=rho,tilted=tilt)
            for arm_name,g in zip(['plus','minus'],u[2:4]):
                H=g+delta
                # Stable positive evaluation throughout.
                a=np.maximum(0.,H)
                b=np.minimum(a,caps)/L
                pos=L*np.exp(w+b)*(-np.expm1(-b))
                gain=pos+L*np.exp(w)*np.expm1(np.minimum(H,0.)/L)
                rec[arm_name]=dict(signed=np.mean(wt*gain).item(),pos=np.mean(wt*pos).item(),
                     sd=np.std(wt*gain).item(),tail2=np.sqrt(np.mean(wt*np.maximum(H-caps,0)**2)).item(),
                     positive=np.mean(wt*np.maximum(H,0.)).item(),max_pos=pos.max().item())
            print(L,tilt,m,k,rho,*['%.6g'%v for key in ['plus','minus'] for v in rec[key].values()],flush=True)
            result.append(rec)
    return result
if __name__=='__main__':
    c=Checks()
    try:res=pilot(c,False)+pilot(c,True)
    finally:c.clean()
    if '--write' in sys.argv:
        with (here/'pilot.json').open('x')as f:json.dump(res,f,indent=2)
