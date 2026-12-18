"""Independent pilot for quadratic support of initial density entropy."""
from pathlib import Path
import sys,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from fast import trials,prepare,hidden,np
tau=.014272

def trial(rec):
    u,m,a,c,k,ell,delta,w=rec.transpose(2,0,1)
    x=w*u
    ell0=np.log(x.sum(1)/np.sum(x*np.exp(-ell),1))
    d=ell0[:,None]-ell
    slope=np.sum(w*d*(u+.26*ell),axis=1)
    curve=np.sum(w*.13*d*d,axis=1)
    theta=np.maximum(0,np.minimum(.886,-slope/np.maximum(2*curve,1e-100)))
    return u,w,ell+theta[:,None]*d,ell+delta

def dual(u,m,P):
    # Exact support: max{endpoint zero, unique stationary point at y>=1/(2P)}.
    lo=np.full_like(u,1/(2*P))
    hi=np.full_like(u,128.)
    def der(y):return np.log(y/u)+m-2*P*(y-u)
    for _ in range(25):
        y=(lo+hi)/2
        above=der(y)>0
        hi=np.where(above,hi,y)
        lo=np.where(above,y,lo)
    left=u-u*m-P*u**2
    z=lo-u
    right=lo*np.log(lo/u)-z+m*z-P*z*z+np.maximum(0,der(lo))*(hi-lo)
    return np.maximum(left,right)
def assess(rec,P):
    u,w,ell,sym=trial(rec)
    slope=(ell+tau*sym)/(1+tau)
    target=dual(u,slope,P)*(1+tau)
    base=(1+tau)*np.maximum(u-2*u*u,0)+.13*(ell**2+tau*sym**2)
    return (w*(target-base)).mean(1)
def main():
    clean,fn=prepare()
    rng=np.random.default_rng(253075267855610)
    try:rec=np.vstack([trials(hidden.node(rng,256),fn) for j in range(72)])
    finally:clean()
    print('u,w,ell,sym quantiles')
    print(np.quantile(np.stack(trial(rec),2).reshape(-1,4),[0,.01,.1,.5,.9,.99,1],axis=0))
    for P in (1.5,1.6,1.7,1.8,1.9,2.,2.1,2.15,2.2,2.3,2.4,2.5,2.6,2.7,2.8,3.,3.2,3.4):
        diff=assess(rec,P)
        charge=diff.mean()/.61667+(.0235**2)*(P-2-1/.52)*(1+tau)
        print(P,charge,diff.mean()/.61667,diff.std(),diff.min(),diff.max())
if __name__=='__main__':main()

