"""Camera A fourth moment using a common centered predictor at both endpoints."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'adjoint'))
from power_mid import inputs,h,iv,R,sqrt
from power_window import n48
def moments():
    p=inputs()
    hi,l1,G,U,var=p['high'],p['low'],p['G'],p['U'],p['var']
    # Restricted quartic Hessian in the mode plane.
    # Fourier coefficient at 2k and its zero frequency are controlled separately.
    from itertools import product
    K={a:1+9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if sum(i*i for i in a)<=9}
    mode=(2,0,0)
    C=sum(2*R(1)/(K[j]*K[i]) for i in K for j in [(2-i[0],-i[1],-i[2])] if j in K)
    b=R('3.36944')
    # Var(sum |X|^2) <= 2 sum E |X|^2 / K by the even gap.
    VB=2*sum(R(1)/x**2 for x in K.values())
    J0=20*hi+hi*b+sqrt(var*VB)+sqrt(U[2]*C)
    D2=(6+J0)/4
    assert D2<p['D2']
    # E F^k D=(k+1)E F^k and Cauchy.
    l2=l1**2*(1+1/(D2-1))
    B2=b*b+VB
    J1=(20*U[2]+sqrt(U[4])*(sqrt(B2)+sqrt(C)))
    FD2=(20*hi+J1)/4
    l3=9*l2**2/FD2
    assert l2>p['low2'] and l3>l2**2/hi
    e2=h*sqrt(D2)+h*h/4*G(4)**2
    # e0=e+h, e=S-F=-hD + h^2 |G|^2/4.
    E02=h*sqrt(D2-1)+h*h/4*G(4)**2
    FE02=(h*sqrt(FD2-3*l1)+h*h/4*U[2]**R('.25')*G(8)**2)**2
    E04=p['e4']+h
    drift=h*(2*sqrt(D2-1)+h*G(4)**2)
    jump=drift**2+4*h*p['m2']+(2*h)**2
    lag=2*var*(1-(1-jump/(2*var))**16)
    assert 0<jump<2*var and lag<p['a']
    vs=hi/30+2*sqrt(hi/30)*E02+E02**2
    # Also use the sign of E[(avg F)(avg D)].
    vs2=p['ms2']-(l1-h)**2
    assert vs2>0 and l1>h
    vs=min(vs.b,vs2.b)
    return locals()
def price4(alpha,c,d,parts=False):
    hi,l1,l2,l3,U,G,e2,E02,FE02,E04,vs,p=[d[k] for k in ('hi','l1','l2','l3','U','G','e2','E02','FE02','E04','vs','p')]
    t=8*h
    assert 0<=alpha<=1 and c>=0
    r=1-alpha
    s1,s2,ms2=p['s1'],p['s2'],p['ms2']
    # T=-r(F-c)+alpha(e+h)
    T2=r*r*(U[2]-2*c*l1+c*c)+2*r*alpha*h*(hi+c*h*G(2)**2/4)+alpha**2*E02**2
    T4=(r*(U[4]-4*c*l3+6*c*c*U[2]-4*c**3*l1+c**4)**R('.25')+alpha*E04)**4
    ST2=r*r*(U[3]-2*c*l2+c*c*hi)
    ST2+=2*r*alpha*h*(2*U[2]-c*l1+c*h*sqrt(U[2])*G(4)**2/4)+alpha**2*FE02+e2*sqrt(T4)
    ET=-r*(l1-c)+alpha*h*h/4*G(2)**2
    s_e=-h*l1+h*h/4*sqrt(U[2])*G(4)**2+e2**2+h*(-h+h*h/4*G(2)**2)
    ST=-r*(l2-2*h*hi-c*s1)+alpha*s_e
    dgamma=2*t**3*ET+6*t*t*ST
    b0=8*t**4+32*t**3*s1+8*t*t*s2
    meanvar=t**4+4*t**3*s1+4*t*t*ms2
    # Conditional-variance mean of each H. Average over three equivalent complex modes.
    mixed=(t*t+2*t*s1)*T2+2*t*sqrt(vs*T4)
    sqmean=alpha**4*meanvar+2*alpha**2*mixed+T4
    avgvar=(alpha**4*b0+4*alpha**3*dgamma+4*alpha**2*(t*t*T2+2*t*ST2))/3
    if parts:
        high=alpha*alpha*(t*t+2*t*s1)+T2
        T2lo=r*r*(l2-2*c*hi+c*c)+2*r*alpha*h*(l1-h*sqrt(U[2])*G(4)**2/4)
        low=alpha*alpha*(t*t+2*t*(l1-h))+T2lo
        assert 0<low<high
        return sqmean,avgvar,low,high
    return 16*(sqmean+avgvar)
def inspect():
    d=moments()
    print('Hessian, D2, F D2, lower moments 2 and 3, lag',*[float(d[z].b) for z in ('J0','D2','FD2','l2','l3','lag')])
    best=(1.,)
    for c in [0,40,60,75,85,95,110,130]:
        v=min((price4(R(k)/1000,R(c)/1000,d).b,k,c) for k in range(810,990,5))
        best=min(best,v)
        print('fourth, alpha 1e-3, center 1e-3',*map(float,v))
    return best


def occupation(N,verbose=False):
    """Return separate squared post-window occupation, without endpoint subtraction."""
    from power_window import prices,band,hyper,rr
    m2,m4,m6=map(R,('.042764','.007452','.004655'))
    z=R('.03138')
    q=(sqrt(m4/4+m6/24+R('.00587')/576)+R('.001375')+N).b
    err=(sqrt(m6/36+z*z*m2/4)+N).b
    odd=(sqrt(m2)+err).b
    rows,cost=prices()
    tail=R(0)
    proposals=[]
    for ((x,_),v) in reversed(list(zip(rows,cost))):
        tail+=v
        t=rr(x)
        c,s=hyper(t)
        central=(c-1)*(1+q*q)+s*odd**2
        k=band(t,R('.225'),q,err)
        cand=central+2*(sqrt(tail)+sqrt(k))**2
        proposals.append((cand.b,x))
    innovation,split=min(proposals)
    r=sqrt(q*q+innovation).b
    if verbose:
        print('prefix error, split, squared innovation',float(N),float(split),innovation)
    return q,r,innovation

def projected(alpha,c,d,q,r,innovation,verbose=False):
    sqmean,avgvar,lo,hi=price4(alpha,c,d,True)
    # h^{-1} active tilt energy in the three photographed shell legs
    # divided by the total. The first shell has three distinct complex modes.
    f=R('.564')
    z=sqrt(R('2.5'))
    assert f>z/(1+z+2*(z-1)**2/3)
    assert r>q
    post=sqrt(f*innovation)
    A=d['lag']
    gap=A-2*hi
    assert gap>0 and (1+r*r)*gap**2<4*(sqmean+avgvar)
    overlap=q*sqrt(sqmean-lo**2)+post*sqrt(avgvar)
    rem=r*sqrt(4*(sqmean+avgvar)-gap**2)
    power=A+rem+2*overlap
    direct=A+r*sqrt(16*(sqmean+avgvar)-A*A)
    assert (1+r*r)*A*A<16*(sqmean+avgvar)
    if verbose:
        print('lag, mean interval, conditional second and variance',*map(lambda x:float(x.b),(A,lo,hi,sqmean,avgvar)))
        print('q, r, projected post radius, projected term, residual, power, direct',
              *map(lambda x:float(x.b),(q,r,post,overlap,rem,power,direct)))
    return min(power.b,direct.b)
def price(even,odd,verbose=True,search=False):
    N=n48(even,odd,verbose=False)
    q,r,innovation=occupation(N,verbose)
    d=moments()
    if search:
        result=min((projected(R(k)/1000,R(j)/1000,d,q,r,innovation),k,j)
                   for k in range(860,976,5) for j in range(0,151,5))
        print('searched price alpha and c parts per 1000',result)
    p=projected(R('.93'),R('.075'),d,q,r,innovation,verbose)
    nu=R('.000748')
    noise=2*nu*(2*d['hi']+(q+r)*sqrt(d['hi']/30))+2*nu**2
    transfer=R('2.36')**2*R('3.26155e-8')
    total=(p+noise+transfer).b
    if verbose:
        print('noise, transfer and total',noise.b,transfer.b,total)
    return min(total,R('.006742437').b)
if __name__=='__main__':
    inspect()
    print('conditional example only')
    price('.00015','.00026',search=True)
