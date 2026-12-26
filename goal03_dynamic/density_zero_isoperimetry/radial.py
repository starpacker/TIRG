import os
from experiment import *
from core import angles
from math import erfc,sqrt,exp
def tight():
    if os.environ.get('ENHANCE'):
        d=Ex('enhance.c')
        d.d.enhanced.argtypes=d.d.cost.argtypes
        d.d.enhanced.restype=None
        d.d.cost=d.d.enhanced
        d.width=5
        return d
    d=Ex('../density_steady_derivative/pilot.c')
    d.d.debit.argtypes=d.d.cost.argtypes
    d.d.debit.restype=None
    d.d.cost=d.d.debit
    return d
def prices(d,n,L,C,tau,left,bounds):
    cam=list(angles())[0][0]
    steps=[0,.125,.25,.375,.5,.625,.75,1,1.25,1.5,1.75,2,2.5,3,3.5,4,5]
    fees=[[L,np.log(C)-1e-12,tau,r]for r in steps]
    if os.environ.get('ENHANCE'):
        for row in fees:row.append(float(os.environ['ENHANCE']))
    rate=np.array([erfc((5.+a)/sqrt(2))/2 for a in steps])
    p=[exp(-i*i/2)for i in left]
    s=p[1:]+[0.]
    def one(k):
        g=np.random.default_rng([302411,k])
        z=g.normal(size=(1024,123))
        z[:,0]=0.
        if len(left)>1:
            a=cam[::3]
            i=k//n
            y=np.sqrt(-2*np.log(g.uniform(s[i],p[i],size=len(z))))
            z[:,a]=z[:,a]/np.linalg.norm(z[:,a],axis=1)[:,None]*y[:,None]
        return d.run(z/np.sqrt(q),fees)
    t=time.time()
    with ThreadPoolExecutor(14)as exe:
        z=np.vstack(list(exe.map(one,range(n*len(p))))).reshape(len(p),n*1024,len(steps),3)
    print('time',time.time()-t,len(p)*n*1024,flush=True)
    for arm in [0,2]:
        for k in [1,10]:
            total=0.
            for j,w in enumerate(left):
                v=z[j,:,:,arm]
                high=np.partition(v,-k,axis=0)[-k]
                gain=((rate[:-1]-rate[1:])*high[1:]).sum()
                if k==10:gain*=2.5
                price=(p[j]-s[j])*(gain+v[:,0].mean())
                print(arm,k,w,*(f'{a:.4g}'for a in [p[j]-s[j],v[:,0].mean(),*high[[0,4,7]],gain,price]))
                total+=price
            print('total',total,flush=True)
if __name__=='__main__':
    d=tight()
    try:prices(d,int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),list(map(float,sys.argv[5:])),None)
    finally:d.clean()
