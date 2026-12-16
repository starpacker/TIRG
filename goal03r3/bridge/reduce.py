"""Bridge from conditional integral enclosures to the actual B marginal KL."""
import series as s
import numpy as np,sys,csv
from pathlib import Path
from mpmath import iv
here=Path(__file__).resolve().parent
for path in ('witness','lag','zero'):sys.path.insert(0,str(here.parent/path))
import project,prices,observer
sys.path.insert(0,str(here.parent/'increment'))
import bound as increments
R=iv.mpf
sqrt=iv.sqrt
iv.dps=50
def exact(x):
    if hasattr(x,'_mpi_'):return x
    if isinstance(x,np.floating):x=float(x)
    if isinstance(x,float):
        n,d=x.as_integer_ratio()
        return R(n)/d
    return R(x)
def show(x):return float(x.mid)
def upward(x):return float(x.b)
def grid(vector=False):
    with (here.parent/'clock/prefix.csv').open() as f:tab=list(csv.reader(f))[1:]
    assert len(tab)==64
    u=[R(0)]+[R(int(a))/10**8 for j,a,b in tab]
    v=[R(0)]+[R(int(b))/10**8 for j,a,b in tab]
    if vector:
        sys.path.insert(0,str(here.parents[1]))
        if vector=='both':
            from goal03r3.vector.even import results
            deduct,rad,credit,d2,ue=results(True)
        else:
            from goal03r3.vector.radial import results
            deduct,rad,credit=results(True)
        assert credit>R(".04560010")
        iv.dps=50
    else:deduct,rad=project.sharp(False)
    even=sqrt(sum(x**2 for x in u[48:64])/16)
    odd=sqrt(sum(x**2 for x in rad[48:64])/16)
    # The last conditional variable is X63.
    wing=sqrt(u[63]**2+v[63]**2-deduct[48])
    if vector=='both':
        even=sqrt(sum(x**2 for x in ue[48:64])/16)
        wing=sqrt(u[63]**2+v[63]**2-deduct[48]-d2[48])
    return even,odd,wing
def combine(e,tail,verbose=True,vector=False):
    # Statistics bound the negative of the unnormalized centered mean,
    # followed by two second moments, 24 leg moments and 2 gradient moments.
    target=R(['1.273945','1.312916'])
    def at(k,i):
        num=exact(e[k,i])+exact(tail[k,i])
        return (num/target).b
    mu=R('.0026')-at(0,0)
    odd,even=[sqrt(at(0,i)) for i in (1,2)]
    if verbose:print('mean lower, odd RMS, even centered RMS',*map(show,(mu,odd,even)))
    ev,od,wing=grid(vector)
    main=mu-ev*even-od*odd
    if verbose:print('prefix factors even, odd, path; main',*map(show,(ev,od,wing,main)))
    cols=[];which=[]
    for i,p in enumerate(s.powers,3):
        best,k=min((at(k,i),k) for k in range(8))
        assert best>0
        cols.append(best**(R(1)/int(p)));which.append(k)
    dp,dz,d4p,d4z,gp,gz,g4p,g4z=[cols[3*i:3*i+3] for i in range(8)]
    A2,A4=cols[-2:]
    if verbose:
        print('choices',which)
        for i in range(0,len(cols),3):print('norms',i+3,*map(show,cols[i:i+3]))
    c=list(map(observer.num,observer.coefficients()))
    a=[1-R('.000975')*(R(k)+R('2.67')) for k in (9,18,45)]
    b=[a[i-1]*a[(i+1)%3] for i in range(3)]
    direct=R(0);corr=R(0);HS2=R(0);move=R(0);drift=R(0);reject=R(0)
    for j in range(4):
        for r in range(j):
            C=[abs(t)*x**(3-j)*y**r for t,x,y in zip(c,a,b)]
            E=[abs(t)*y**(3-j)*x**r for t,x,y in zip(c,a,b)]
            def product(ci,u,v):return sum(t*x*y for t,x,y in zip(ci,u,v))
            direct+=(product(C,gz,dp)+product(E,dz,gp))/4000
            corr+=wing*(product(C,g4z,d4p)+product(E,d4z,g4p))/4000
            lag=j-r-1
            h2=sqrt(product(C,C,[u**2 for u in dp])/12)
            h4=sqrt(product(C,C,[u**2 for u in d4p])/12)
            weight=R(3-r)/14
            HS2+=weight*h2**2
            move+=weight*prices.displacement(lag,h2,h4)**2
            drift+=weight*(h4*22604/10**6)**2
            reject+=weight*prices.rejection(lag,R(0),h4)**2
    m=sqrt((A2+sqrt(move)+sqrt(drift))**2/500+
           (2*HS2+(A4*R('15.82')+sqrt(reject))**2)/10**6)
    mart=wing*sqrt(R(14))*m/8
    stop=main-direct-corr-mart
    if verbose:print('reverse deterministic mean, centered, m, martingale, stop lower',
                     *map(show,(direct,corr,m,mart,stop)))
    fee=observer.mean_charge()
    raw=observer.second()
    inc=increments.second(d4p,g4p)
    second=min(raw.b,inc.b)
    if verbose:print('raw and increment second upper',upward(raw),upward(inc))
    y=stop-fee
    if y>0:
        signal=R('.004')*y
        lower=2*signal**2/second
    else:lower=R(0)
    print('stopping fee, raw second, normalized mean lower, KL lower',*map(show,(fee,second,y,lower)))
    return y,second,lower
def final(vector=False):
    import leg_price as lp
    import price as p
    e,ell,Z=s.combine()
    print('nearest gate, normalizer check',ell,Z)
    # Increase the preannounced endpoint buffer to 2e-9.
    e=np.nextafter(e+1.7e-9,np.inf)
    assert ell>1.e-10
    root=here.parent/'bridge_tail'
    tails=p.price(np.load(root/'upper.npz')['top'])
    def out(v):return np.nextafter(float(v),np.inf)
    fees=np.empty_like(e)
    fees[:,:3]=[out(tails[1]),out(tails[0]),out(tails[0])]
    fees[:,3:]=lp.table(np.load(here/'leg.npz')['top'])
    return combine(e,fees,vector=vector)
if __name__=='__main__':final('both' if '--both' in sys.argv else '--vector' in sys.argv)
