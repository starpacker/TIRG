"""Independent static support and time-propagation reconstruction; no simulations."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as Q
import csv,json,sys
from mpmath import iv
here=Path(__file__).resolve().parent
top=here.parents[1]
case=here.parent/'upper_a'
up=top/'goal03r3'
sys.path.insert(0,str(up/'orthogonal/overlap'))
from harmonic import harmonic
iv.dps=57
R=iv.mpf
sqrt=iv.sqrt
exp=iv.exp
def r(x):
    x=Q(x)
    return R(x.numerator)/x.denominator
def ceiling(v,n=15):
    t=int(float(v.b)*10**n)+3
    while r(Q(t,10**n))<=v:t+=1
    while r(Q(t-1,10**n))>v:t-=1
    assert r(Q(t,10**n))>v
    return f'{t//10**n}.{t%10**n:0{n}}'
def source():
    text=(case/'freeze.md').read_text('utf8')
    for filename in ('formal.py','project.c','project.py','probe.py'):
        q=sha256((case/filename).read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()
        assert q in text
    records=sorted((case/'raw').glob('*.json'))
    assert len(records)==256
    dig=sha256()
    total=hits=0
    seen=set()
    for i,f in enumerate(records):
        raw=f.read_bytes().replace(b'\r\n',b'\n')
        dig.update(raw)
        x=json.loads(raw)
        assert x['j']==i and x['n']==65536 and x['seed']=='9039228385026784602310297284318'
        assert len(bytes.fromhex(x['sha']))==32
        seen.add(x['sha'])
        assert x['maximum']<61 and x['lower']<0
        hits+=x['hits'];total+=x['lower']
    assert hits==0 and len(seen)==256
    assert dig.hexdigest()==paper['integral']['sha_rows']
    assert total==paper['integral']['total']
    print('frozen source hashes, row hashes, total',4,len(seen),total)
    # LP multiplication statistic and normalization are separate stages.
    assert exp(-r('7.72'))<r('.00045')
    return (Q('7.72')-Q(total,2**44))*61/(Q('.95')*2**24)
def constants():
    g=r('4.6');D=r('.1');eta=exp(-r('.4512'))
    t=R('.85');l=R('1.75');d=t/l-D
    k=2*sqrt(eta/R('.09'))
    h=(t*g-D*k)/d
    assert h>g>g/(2-1/l)>1/(2*d)
    # For wr, maximize z^2/2+2az+a^2-z^4/24 by a tangent in z^2.
    a=r('2.28')/r('2.68')*(1-r('.99732')**27)
    u=r('2.5')
    # 2 a z <= a z^2/u + a u
    exponent=6*(r('.5')+a/u)**2+a*u+a*a
    wr=exp(exponent)
    assert wr<r('6.2')
    f=r('.007')/r('.6')+r('.034')/r('.36')
    price=exp(r('1.5'))*(r('1.37')+f)+r('6.2')*(8+1/(4*d))
    assert price<r(paper['propagation']['cap'])<61
    # Compute the 38 lower-grid d's as positive roots of their common quadratic.
    L=r('1.37')
    lam=1/(exp(L)-1)
    w=iv.cosh(r('1.74')) if hasattr(iv,'cosh') else (exp(r('1.74'))+exp(-r('1.74')))/2
    v=sqrt(1+2*lam+lam*lam*w*w)-lam*w
    for i in range(38):
        low=r('.94')*i/38
        high=r('.94')*(i+1)/38
        # d is chosen by lambda*d + v*sqrt(low*d)=1+lambda.
        assert lam*(high+r('.001'))+v*sqrt(low*(high+r('.001')))<1+lam
    print('Huber threshold floor, W R_sigma ceiling, global cap',float(h.a),float(wr.b),float(price.b))
def spectral():
    n=48
    b=Q(107,4800)
    # T=sum z^j. 1-z^n+bT is stationarily bracketed by derivative/ z^47.
    x0=Q(0);x1=Q(1)
    def sign(x):
        v=x.numerator;w=x.denominator
        return 107*sum(j*v**(j-1)*w**(n-j) for j in range(1,n))-4800*n*v**(n-1)
    assert sign(x0)>0>sign(x1)
    for _ in range(80):
        c=(x0+x1)/2
        if sign(c)>0:x0=c
        else:x1=c
    upper=1-x0**n+b*(1-x1**n)/(1-x1)
    assert upper<Q(paper['propagation']['C'])
    return r(upper),r(b)
def expression():
    src=top/'research338/excess.csv'
    assert sha256(src.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='efc19e764987a9a66c49cc918eaea1a7c718aacacda25f176b3b2eefb50b9c79'
    with src.open() as inp:
        tab={int(i):Q(int(v),64*10**36) for i,v in csv.reader(inp)}
    tail=sorted(k for k in tab if k>=568)
    assert tail[0]==568 and tail[-1]==4700
    z=tab[568]
    # The old signed.py uses 20 in place of 2*(10-.047).
    s=z*Q(568,10**5)+sum(tab[k]*Q(j-k,50000) for k,j in zip(tail,tail[1:]))+2*(10-Q(47,1000))*tab[4700]
    rare=(123*r('1e-7'))**2*exp(-R(225))*R(2)**r('65.5')*123*125*127*129
    s=r(s)+rare
    # rho,epsilon are upstream; all other time propagation recomputed here.
    rho,eps=harmonic()
    C,b=spectral()
    assert rho>r('.11729928') and eps<r('2.194e-10')
    n=48
    g,p,beta=r('4.6'),r('1.09'),r('.46')
    powers=[exp(r('.01136')*i) for i in range(n)]
    assert beta*(p*powers[-1]-1)<1
    loss=R(0)
    for i in range(1,n):
        v=powers[i]
        odd=sqrt(2*i*s)+(1-1/p)*sqrt(r(z))
        loss+=sum(powers[i:])*2*g*g*(r(z)/v+v*(odd/(v-1/p))**2)
    W=sum(a*a/(1+1/beta-p*a) for a in powers)/n
    a=max((sum(powers)+W*C/(rho+b)).b,((sum(powers)+W*C/b)/r('1.75')).b)
    d=loss+W*2*n*n*g*g*eps*rho/(C*(1-rho))
    e,o=inputs['T4_time_forms_even_odd']['pre_only']
    E=8*r(e)+sqrt(n)*r('495e-9')
    O=8*r(o)+sqrt(n)*r('955e-9')
    price=(E*E+O*O/(1+beta))*a+d/a
    assert price<r(paper['propagation']['prep_dual'])
    prep=r('.85')*price
    guard=3*r('.1')*exp(-r('.4512'))/r('.09')*64*r(tab[470])
    assert prep<r(paper['propagation']['prep_price'])
    assert guard<r(paper['propagation']['barrier'])
    print('C, prep dual, prep price, same-state surcharge',*[ceiling(v) for v in (C,price,prep,guard)])
    return prep+guard+r(inputs['A_mixture_dynamic_upper'])
def check():
    c=source()
    constants()
    transfer=expression()
    print('unscaled WU clipped expectation ceiling',ceiling(r(c)))
    t=Q(9**9,10**10*8**9)*Q('2.559')**10
    assert r(t)<r(paper['integral']['tail'])
    for q in ('1.273','1.2929168'):
        static=r(c/Q(q)+t)
        d=(static+transfer)/(1-exp(-r('1.37')))
        A=d*r(inputs['A_Dv_multiplier'])+r(inputs['A_log_tail_upper'])
        B=d*r(inputs['B_posterior_even_Dv_multiplier'])+r(inputs['B_posterior_sign_multiplier'])*r(inputs['B_drive_information_upper'])+r(inputs['B_tail_offset_upper'])
        if q=='1.273':
            assert static<r(paper['integral']['static']) and d<r(paper['Dv'])
            assert A<r(paper['A_upper']) and B<r(paper['B_upper_with_previous_kappa'])
        print('normalizer lower, static, D_v, A upper, B upper at old sign allowance',q,*[ceiling(v) for v in (static,d,A,B)])
if __name__=='__main__':
    assert __debug__
    inputs=json.loads((up/'CERTIFICATE.json').read_text('utf8'),parse_float=str)['certified_inputs']
    paper=json.loads((case/'price.json').read_text('utf8'))
    check()
