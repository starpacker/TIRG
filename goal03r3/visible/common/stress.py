"""Independent price challenge with arbitrary masses and engineering centers.
No simulated transition of the physical chain."""
import rows as r
from rows import np,a,b,k,tau,L,T,huber,x0
from pathlib import Path
from mpmath import iv
from fractions import Fraction
import csv
def proof_inputs():
    iv.dps=48
    R=iv.mpf
    a=R(4);b=R(".17");tau=R("1.09")
    eta=iv.exp(-R(".00096")*480)
    F1=R(".007")/R(".6")+R(".034")/R(".36")
    cap=iv.exp(R("1.5"))*(R("1.37")+F1)+R("6.2")*(8+1/(4*(tau-a*b*b)))
    assert cap<62
    assert tau*25-5-4*a*b*eta>20
    assert iv.exp(-R("7.70"))<R(".00048")
    file=Path(__file__).resolve().parents[3]/"research338/excess.csv"
    with file.open() as fp:
        v=[int(q) for t,q in csv.reader(fp) if int(t)==480]
    assert len(v)==1
    excess=R(v[0])/10**36
    print("s,eta,excess",R(".2304"),eta,excess)
    print("positive truncation, risk",cap,iv.exp(-R("7.70")))
    fee=3*a*b*eta*excess
    print("barrier transfer",fee.b)
    assert fee<R("1.431e-6")
def challenge():
    from pilot import setup,small
    hold,fn=r.cone()
    rng=np.random.default_rng(455831)
    d=setup(4096)
    v=r.prices(d,fn)
    print("original pilot, mean, peak",v.mean(),v.max())
    for l in range(0,4096,128):
        t=[x[l:l+128] for x in d]
        low=small(t,a,b,k,tau,L,T,r.x0,r.n)[0]
        assert np.max(abs(low-fn(t)))<1e-10
    N=32768
    phi=lambda p:np.maximum(0,p)**2
    eta=np.exp(-.00096*k)
    g=2*np.sqrt(b*eta)
    m=rng.uniform(-.96,.96,N)
    A=np.exp(rng.uniform(-2,2,N))
    R=np.array([A*(1+m),A*(1-m)])
    w=rng.normal(1,.3,R.shape)
    W=np.abs(rng.normal(1,.5,R.shape))
    avg=lambda y:np.mean(R*y,axis=0)
    delta=lambda y:np.mean(np.array([[1],[-1]])*R*y,axis=0)
    data=np.array([np.ones(N),A,m,avg(w),delta(w),avg(W),delta(W)])
    bound=r.prices(data,fn)
    minimum=[]
    la=1/np.expm1(L)
    V=np.sqrt(1+2*la+(la*np.cosh(T))**2)-la*np.cosh(T)
    for i in range(24):
        e=np.exp(rng.uniform(-6,2,N))
        if i%2==0:e=np.abs(1+rng.normal(0,.09,N))
        t=rng.uniform(-1,1,N)
        if i%3==0:t=np.sign(t)
        p=e*np.array([1+t,1-t])
        u=p/R
        D=np.maximum(e,((-V*np.sqrt(e)+np.sqrt(V*V*e+4*la*(1+la)))/(2*la))**2)
        C=np.minimum(-np.log(e),-np.log(D)+2*np.log((1+la)/(la+V*np.sqrt(e/D)))+(D-e)*la/(1+la))+e-1
        psi=a*(phi(g-b*W-u)-phi(g-b*np.maximum(0,w)-eta/np.maximum(u,1e-200)))
        opt=w+np.clip(u-w,-huber,huber)
        diff=avg(tau*(opt-w)**2+2*tau*huber*abs(opt-u)+psi)
        margin=bound+diff-C-r.fx(t)
        minimum.append(margin.min())
        assert margin.min()>-1e-10
    print("extreme charges checked",len(minimum)*N,"margin",min(minimum))
    # Defect on unshifted physical pairs.
    z=np.exp(rng.uniform(-5,5,R.shape))
    G=a*phi(g-b*np.maximum(0,w[::-1])-z)
    H=a*phi(g-b*np.maximum(0,w)-eta/z)
    rhs=a*g*g/2*np.maximum(0,np.log(eta/z.prod(0)))
    assert np.all(np.mean(G-H,axis=0)<=rhs+1e-12)
    print("physical pairs checked",N)
if __name__=="__main__":
    proof_inputs()
    challenge()
