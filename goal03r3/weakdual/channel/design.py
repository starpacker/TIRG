"""Static pilot for exact variation of the hidden binary channel."""
from pathlib import Path
import sys,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'orbit_flow'))
import orthogonal as orth
from orthogonal import st,K,np,hidden

def sample(rng,n,fn):
    x=hidden.node(rng,n)
    return np.stack([orth.trial(x,fn),orth.trial(np.where(st.hi,x,-x),fn)],axis=1)
def terms(rows,a0,l,g,C):
    y,m,a,c,k,ell,delta,w=rows.transpose(2,0,1)
    x=w*y
    ell0=np.log(x.sum(1)/np.sum(x*np.exp(-ell),1))
    d=ell0[:,None]-ell
    k0=np.exp(-16*(2*a0+l))
    # Quotient conditional cross term, constrained to a common orbit coefficient.
    slope=np.sum(w*d*(y+.26*ell),axis=1)
    curve=np.sum(w*.13*d*d,axis=1)
    theta=np.maximum(0,np.minimum(k0,-slope/np.maximum(2*curve,1e-100)))
    init=theta*(slope+theta*curve)/2
    L=np.exp(-15*(2*a0+l))
    b=np.minimum(k,g)
    gain=L*(.5*b-.25*b*b)
    t=16*L*g
    sym=t*(y*delta+.13*delta*(2*ell+delta))
    drift=np.maximum(4*(a-a0),0)+np.minimum(c*c/(2*l),2*abs(c))
    J=drift+t*(a+c)-gain
    A=16*m*J
    S=16*C*J**2
    avg=lambda f:(w*f).mean(1)
    return np.stack([init,avg(sym),avg(A),avg(S),avg(16*drift*m),avg(16*gain*m)],axis=1),t
def pilot():
    clean,fn=orth.prepare()
    try:
        rng=np.random.default_rng(551983633)
        clock=time.time()
        rec=np.vstack([sample(rng,256,fn) for _ in range(80)])
        print('time in seconds',time.time()-clock)
        print('quantiles')
        print(np.quantile(rec.reshape(-1,8),[.05,.5,.8,.9,.95,.99,1],axis=0))
        def cost(a,l,g,C,verbose=False):
            T,t=terms(rec,a,l,g,C)
            raw=T[:,:4].sum(1)
            value=raw.mean()/.636055+t*.02275+4/C*.027**2
            if verbose:print(a,l,g,C,'value, t, mean, sd, min, max, parts',value,t,raw.mean(),raw.std(),raw.min(),raw.max(),T.mean(0)/.636055)
            return value
        candidates=[(cost(a,l,g,32),a,l,g) for a in (.0025,.003,.0035,.004,.0045,.005,.006)
                  for l in (.0005,.001,.0015,.002,.003,.004,.006,.008)
                  for g in (.0005,.00075,.001,.00125,.0015,.00175,.002)]
        _,a,l,g=min(candidates)
        print('best',a,l,g)
        for C in (4,8,16,32,48,64):cost(a,l,g,C,True)
    finally:clean()
if __name__=='__main__':pilot()
