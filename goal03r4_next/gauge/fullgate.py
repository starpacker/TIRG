"""Independent one-step Gaussian quadrature, without any accept decisions."""
from testing import *
seed=456787349871720052339038800733
count=512
def block(j,panel):
    rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
    v=[]
    for i in range(32):
        x,z=ether.pair(rng,4096)
        raw,t=panel(x,z)
        lw,A,B,C=raw.T
        p=np.exp(np.minimum(0.,A))
        q=np.clip(np.exp(-.0025*np.logaddexp(0.,-(B+C)/.005)),.1,.999935)
        g=rel_entr(p,q)+rel_entr(1-p,1-q)
        w=np.clip(t.mean(1),0.,9.)
        v.append(16*np.exp(lw)*g*(w+4.6*g))
    x=np.concatenate(v)
    y=reduce(x,2070,False)
    return dict(j=j,total=sum(map(int,y)),sha256=hashlib.sha256(y.tobytes()).hexdigest(),
                mean=float(x.mean()),maximum=float(x.max()),over=int(np.sum(x>2070)))
if __name__=='__main__':
    mode=sys.argv[1]
    panel=None
    if mode!='check':
        from device import Panel
        panel=Panel(4096)
    out=run('fullgate',block,count,mode,panel,4)
