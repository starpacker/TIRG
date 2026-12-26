"""Non-inferential dilation diagnostic; the integrals always refer to gamma."""
from experiment import *
from core import angles,Q
from math import sqrt,erfc
def run(d,n,L,C,tau,f,g,mark=0):
    cam=list(angles())[0][0]
    steps=np.r_[0.,.125,.25,.375,.5,.625,.75,1,1.25,1.5,1.75,2,2.5,3,3.5,4,5]
    scale=np.full(123,float(g));scale[cam]=f;scale[0]=1
    S=scale.max()
    T=sqrt(S*S-1)
    fees=[[L,np.log(C)-1e-12,tau,r*S]for r in steps]
    def one(k):
        x=scan(k)
        norm=np.sqrt((x*x)@(q*(scale**2-1)))
        u=d.run(x*scale,fees)
        W=scale.prod()*np.exp(-.5*np.maximum(0,norm[:,None]-T*steps)**2)
        return u*W[:,:,None]
    t=time.time()
    with ThreadPoolExecutor(14)as exe:a=np.vstack(list(exe.map(one,range(n))))
    print('time',time.time()-t,len(a),flush=True)
    for j in (0,1,2):
        label=f'arm {j} L {L} C {C} tau {tau} f {f} g {g}'
        print(label,flush=True)
        charges=np.zeros(4)
        for k,r in enumerate(steps):
            x=a[:,k,j]
            highs=np.sort(x)[-np.array([1,5,20,100])]
            if k:
                charges+=highs*np.array([.5*erfc((a+steps[k-1])/sqrt(2))-.5*erfc((a+r)/sqrt(2))for a in [5,4.9,4.72,4.46]])
            if j!=1:print(r,*(f'{t:.3g}'for t in [x.mean(),x.max(),*charges]),flush=True)
if __name__=='__main__':
    d=Ex()
    try:run(d,int(sys.argv[1]),*map(float,sys.argv[2:]))
    finally:d.clean()
