"""Float-only search for unconstrained components of the worst stationary density."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_hist_scale'))
from spectral import *
sys.path.insert(0,str(root.parent/'density_lag_sparse'))
from propose_rank import q,weight,orbit
def inventory(work):
    hs=wordlist(work)
    a=setting(work)
    nu=a[:,0]/500+144
    p=nu-144
    dp=p+np.where(p<0,0,float(alpha)*nu)
    wt=dp/np.sqrt(abs(p))
    div=float(d)+(.357-.301)*dp
    assert all(abs(nu[j]-sum(q[i]for i in h)/500)<1e-8 for j,h in enumerate(hs))
    return hs,nu,wt,div
def side(work,cam,tag,wt):
    y=np.frombuffer(gzip.decompress((site/('301'+cam+tag+'.gz')).read_bytes()),'<i8')
    _,_,_,o=target(work,cam,tag)
    t=y[-1]/D
    return o[:,0]*(t/FG)-wt*(y[:-7960]/D),t
def study(work):
    hs,nu,wt,div=inventory(work)
    n=np.array(list(map(len,hs)))
    hist=setting(work)[:,1]/Y*np.sqrt(abs(nu-144))
    _,l,t,s=[float(i)/10**12 for i in read('density_hist_radius/357')['point']]
    r=hist/(1+t+(nu<144)*l)
    V=[]
    for cam,tag in records():
        g,tau=side(work,cam,tag,wt)
        e=g/(2*div)
        delta=e-r/nu
        scale=div/tau
        print(cam,tag,'norm',e@e,'tau',tau,flush=True)
        for d0 in range(5,13):
            i=n==d0
            x=e[i];w=scale[i];u=delta[i]
            cut=np.sort(w*u*u)
            print(d0,i.sum(),'density',round(x@x,6),'diagonal',round(w@(u*u),5),'parts',*[round(sum(cut[-k:]),6)for k in (300,2000,8000)],flush=True)
        V.append(delta)
    print(np.corrcoef(np.stack(V)[:,n>=5]))
if __name__=='__main__':study(Path(sys.argv[1]))
