"""Static first and last prefix controls. No innovations or dynamics."""
from pathlib import Path
import sys,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hidden'))
from field import st,ether,np,K,real,fourier,direct,prepare
def project(y,x):
    norm=np.sum(x*x,axis=1)
    den=np.where(norm>0,norm,1)
    return np.sum(y*x,axis=1)**2/den
def data(x,v):
    r,d,t=v.transpose(1,0,2)
    o=(d-t)/2
    a=.00025*np.sum(r*r,axis=1)
    c=.0005*np.sum(r*d,axis=1)
    p=4*np.maximum(0,a-.003)+np.minimum(c*c/.003,2*abs(c))
    k=.0005*np.sum(o*o,axis=1)
    par=.0005*project(o,r)
    normal=np.maximum(0,k-par)
    sym=.00025*np.sum((d+r)**2,axis=1)
    orth=.00025*np.maximum(0,np.sum(d*d,axis=1)-project(d,r))
    w=ether.trials(x)[0][:,::-1]
    W=np.exp(.3*st.norm(x)-np.mean(st.space(x)**4,axis=1)/24)
    i=np.arange(16)[None,:]
    decay=np.exp(-.0075*(15-i))
    gain=np.minimum(.000446,decay*(.49975*normal[:,None]+.5*np.exp(-.0075)*par[:,None]))
    innovation=gain-.446*np.minimum(normal,.001)[:,None]
    assert innovation.min()>-1e-13
    losses=(1-decay)*p[:,None]
    early=.000892*i*sym[:,None]
    private=.000892*orth[:,None]
    return W,w,np.stack((np.maximum(0,innovation),losses,early,private+np.zeros_like(early)),axis=2)
def test(rng,n,fn,check=False):
    x=fourier(rng.standard_normal((n,123)))/np.sqrt(K+1.6)
    y=fn(x)
    if check:
        f=direct(x)
        assert np.allclose(f,y,atol=1e-10,rtol=1e-10)
        print('FFT discrepancy',np.max(abs(f-y)))
    return data(x,y)

def gain(W,w,p,L=500):
    c=p.sum(2)
    t=np.minimum(c,np.maximum(0,w)/(2*L))
    return W*np.sum(t*(w-L*t),axis=1)
if __name__=='__main__':
    g,f,_=prepare()
    rng=np.random.default_rng(5839126981292)
    try:
        start=time.time()
        W,w,p=[np.concatenate(s) for s in zip(*(test(rng,128,f,i==0) for i in range(32)))]
        print('cost minutes',(time.time()-start)*2**18/len(W)/60)
        print('nominal gains',np.mean(W[:,None]*np.sum(w[:,:,None]*p,axis=1),axis=0)/.62)
        for L in (300,400,500,600,800,1000):
            score=gain(W,w,p,L)
            print(L,score.mean()/.62,score.mean()/.62-16*.0009/(4*L))
    finally:g()

