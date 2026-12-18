"""Independent computation of the new B prices. Old time-form and clock inputs are shared."""
import sys,json,csv
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from itertools import product
here=Path(__file__).resolve().parent
src=here.parent/'b_lower'
sys.path.insert(0,str(src))
import old as data
from mpmath import iv
import numpy as np
iv.dps=50
R=iv.mpf
s=iv.sqrt
E=iv.exp
def r(x):
    y=F(x)
    return R(y.numerator)/y.denominator
def receipt():
    frozen=(src/'freeze.md').read_text('utf8')
    for name in ('onefield.py','formal.py'):
        assert sha256((src/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest() in frozen
    entries=[json.loads(t) for t in (src/'formal.jsonl').read_text().splitlines()]
    assert [t['k'] for t in entries]==list(range(128))
    assert len(set(t['sha'] for t in entries))==128
    n=sum(v['size'] for v in entries)
    total=F(sum(v['total'] for v in entries),10**6)
    peak=F(max(v['mx'] for v in entries),10**6)
    theta=F(95,100*10200000)
    assert n==2**21 and theta*peak<1
    assert E(r('1.5'))*(1700-206)**2<10200000
    risk=E(-r('7.61'));assert risk<r('.000495472')
    price=(F('7.61')/theta+total/(1-theta*peak))/n
    v=s(r(price/F('1.2929168')))
    assert v<r('5.905966')
    print('raw count, total, peak, clipped price, RMS, risk',n,total,peak,float(price),float(v.b),float(risk.b))
    return v
def gate():
    q=[1+9*sum(a*a for a in z) for z in product(range(-3,4),repeat=3) if sum(a*a for a in z)<=9]
    n=len(q)
    assert (n,sum(q),sum(x*x for x in q))==(123,6495,408471)
    assert sum(x in (10,19,46) for x in q)==42
    y=r('5.4');g=R(250);h=R(1)/1000;sigma=s(2*h)
    C=s(s(45));J=s(s(sum(1/R(x)**2 for x in q)))
    nu=h*(s(82*g)+C*y**3/6)
    u=y+C*nu
    a=82+s(45)*u*u/2
    T=408471+6495*y*y+n*u**4/4
    eps=C*J*nu
    # Largest eigenvalue of a two-dimensional shear.
    b=eps/s(R(8))
    lam=((s(4+b*b)+b)/2)**2
    d=(2-h*a)/4-eps/s(R(288))-eps*eps/24
    mean=T*h*h/2
    var=T*h**4*a*a/2
    assert d>0 and 4*d*mean>h*a*lam/2
    root=(mean+s(mean*mean+var))/2
    rem=3*(n*h*y)**2+15*(sigma*s(n))**6/36
    P=g+82*nu**2+u**4/6
    prod=(h*n*P)**2+2*n*(C*nu*u)**2+15*sigma**6*n**2*(nu/h)**2/36
    others=h*(2*s(prod)+2*s(2*h*T*rem)+rem)/4
    others+=sigma**3*s(R(15))*n*y/24
    others+=h*s((n*h*(g+y**4/6))**2+2*n*(C*y*nu)**2)/2
    others+=sigma*s(n)*nu*C*y*nu/(4*s(2*iv.pi))
    K=1-E(-root-others)
    p=E((n-g)/2)*(g/n)**(R(n)/2)+E(r('.3')*y*y-y**4/24)/r('.54')
    c=r('57.82')**2
    t=R(1700)
    good=(12*t/11-t)*(11*K*c/(12*t))**12
    bad=c*p**(R(11)/24)
    assert K<r('.369264837') and p<r('2.33e-9')
    print('gate, exceptional mass, good and bad RMS tails',*[float(v.b) for v in (K,p,good,bad)])
    return good+bad
D2,D02,D4,D04,G2,G02,G4,G04=[list(map(R,t.split())) for t in [
 '.313569 .280129 .205248','.224360 .213677 .174759',
 '.474314 .455066 .435090','.442078 .437598 .431617',
 '.069011 .084499 .119186','.060006 .072495 .094867',
 '.549428 .549526 .550011','.549408 .549471 .549678']]
def legs(j,k):
    a=[1-F('.000975')*(q+F('1.67')) for q in (10,19,46)]
    b=[a[i-1]*a[(i+1)%3] for i in range(3)]
    diff=[u**4-v**4 for u,v in zip(a,b)]
    c=[F('.115'),0,F('.92')]
    c[1]=-(c[0]*diff[0]+c[2]*diff[2])/diff[1]
    assert min(c)>0
    return [(r(w*u**(3-j)*v**k),r(w*v**(3-j)*u**k)) for w,u,v in zip(c,a,b)]
def martingale(excess):
    H=L=M=D=R(0)
    c=r('57.82')**2;T=c**(R(1)/11)*excess**(R(10)/11)
    def joint(u,v):
        p=R(13)/2
        tail=(r('49.07')**2/p)**p*((p-1)/2500)**(p-1)
        return min(((v*r('39.15'))**2).b,(2500*u*u+tail*v*v).b)
    for j in range(1,4):
        for k in range(j):
            l=j-k-1
            w=R(3-k)/14
            a,b=[s(sum((leg[0]*y)**2 for leg,y in zip(legs(j,k),x))/12) for x in (D2,D4)]
            fb=joint(a,b)
            h=s(fb/3)/1000
            u=s(a*a/500+h*h)
            m=h+s(r('.002')/3)*s(s(r('.008767')))*b
            lag=s(l*u*u+l*(l-1)*u*m)
            H+=w*a*a
            L+=w*(lag+h)**2
            M+=w*(l*m+h)**2
            first=s((206*a*a+s(R(5)/3)*excess*b*b)/500)
            second=s((206*fb+T*c*b*b)/3)/1000
            D+=w*(l*first+(l+r('.5'))*second)**2
    A=r('.021594')
    B=s(206*A*A+excess*r('.103204')**2)
    grad=A*A+L+2*A*s(min(L.b,M.b))
    m=s(2000*grad+2*H+(B+s(D))**2)/1000
    print('gate RMS, first and second martingale parts, total',*[float(v.b) for v in (excess,B,s(D),m)])
    assert m<r('.001276044')
    return m
def histogram(control):
    # Expand coefficients directly from the two even polynomials, omitting
    # each negative contribution only AFTER joining equal powers.
    u,a,extra,mu=data.conditioned.moments(control)
    for t in range(5):
        c=R(t)/4
        v=u*u/8-u/2
        alpha=[(1-c)*v,R(0),(1-c)*a/2,R(1)/6,R(1)/24]
        b=1+c*v;w=c*a/2
        p=a*a+2*b*w
        price=s(p*p*mu[2]+2*p*w*w*mu[3]+w**4*mu[4])
        coeff=[R(0)]*9
        for i,x in enumerate(alpha):
            for j,y in enumerate(alpha):coeff[i+j]+=x*y
        e=s(sum(max(x.b,R(0))*m for x,m in zip(coeff[::2],mu)))+extra
        yield b*b,price,e
def paired(radius):
    z=E(R(1)/32);price=R(0)
    for n in (48,52,56,60):
        for j in range(1,4):
            for k in range(j):
                lag=j-k-1
                i=n+1+k
                choices=[]
                for B,p,e in histogram(i):
                    total=R(0)
                    for a,(C,F0) in enumerate(legs(j,k)):
                        lead=G02[a]*s(B*D2[a]**2+p*D4[a]**2)
                        adj=G2[a]*s(B*D02[a]**2+p*D04[a]**2)
                        prod=C*G04[a]*D4[a]+F0*D04[a]*G4[a]
                        total+=C*lead+F0*adj+(radius(i)+e)*prod
                    choices.append(total.b)
                price+=min(choices)*s(z**lag)/16000
    return price
def merge(m):
    # One prespecified option is enough; avoid taking maxima over strategies.
    ratio=r('1.273945')/r('1.2929168')
    sig=s(ratio);tau=s(sig)
    with np.load(data.root/'weighted/mean.npz') as q:
        assert len(set(q['sha']))==32
        stat=(9-F(sum(map(int,q['total'])),2**44))/(F('.8')*262144)
    lead=r('.0026')-(r(stat)+8*r('1.722529e-7'))/r('1.2929168')
    clip=r('2.559')**5/50000*s(r('.002307456')**2+r('.002315679')**2)
    src=data.forms.charge(data.same.capped('1',0,0))
    same=data.prior.proof('1',src,F(3,5))
    radius=data.prior.radius('1',src)
    band,paid=data.prior.band_price('1',radius)
    e=paired(radius)
    h4=s(sum((x[0]*r('.475'))**2 for x in legs(3,0))/12)
    drift=r('41.47')**2/(1000*s(R(3)))
    lag=drift+s(r('.002'))*(R(5)/3)**r('.25')*r('39.15')
    extra=(r('39.15')*r('.103204')+(2*lag+drift/2)*h4)/1000
    cross=s(r('.002'))*r('.051')*(3*m+extra)
    mart=E(R(1)/32)*s(56)*(s(band-paid)*m+s(paid)*cross)/16
    stop=lead-sig*(clip+same+e)-r('.000020328')-tau*mart
    mu=(stop-r('1.0784479449e-6'))/250
    M=r(data.raw['triple']['second'])
    kl=2*mu**2/M
    print('D=1, same, static, mart, stop, signal, second, KL',*[float(z.a) for z in (sig*same,sig*e,tau*mart,stop,mu,M,kl)])
    assert stop>r('.00210909249050')
    assert mu>r('8.43205617026e-6') and M<r('6.3057150505e-6')
    assert kl>r('2.2550835452e-5')
    data.prior.rebase.guard()
if __name__=='__main__':
    assert __debug__
    merge(martingale(receipt()+gate()))
