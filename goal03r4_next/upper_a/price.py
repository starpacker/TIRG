"""Analytic propagation and one-column static support. Conditional assumptions in PROOF.md."""
import sys,json
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
here=Path(__file__).resolve().parent
past=here.parents[1]/'goal03r3'
sys.path.insert(0,str(past/'orthogonal/overlap'))
from signed import R,S,iv,harmonic,excess,data,N
assert N==48 and __debug__
def r(x):return R(x.numerator)/x.denominator
def up(x,n=15):
    candidate=int(float(x.b)*10**n)
    while R(candidate)/10**n<=x.b:candidate+=1
    return f'{candidate//10**n}.{candidate%10**n:0{n}}'
def spectral(d):
    """Enclose unique stationary point of 1-z^N+d*(1+z+...)/N on [0,1]."""
    def derivative(x):
        return d*sum(i*x**(i-1) for i in range(1,N))/N-N*x**(N-1)
    l,h=F(0),F(1)
    assert derivative(l)>0>derivative(h)
    for _ in range(36):
        m=(l+h)/2
        if derivative(m)>0:l=m
        else:h=m
    assert derivative(l)>0>=derivative(h)
    C=1-l**N+d*sum(h**i for i in range(N))/N
    return r(C).b
def propagation():
    d=F('1.07')
    C=spectral(d)
    rho,eps=harmonic()
    assert rho>R('.11729928') and eps<R('2.194e-10')
    b=r(d)/N
    lam=R('1.75');g=R('4.6')
    U,V=C/(rho+b),C/b
    cost=2*N*N*g*g*eps*rho/((1-rho)*C)
    x=json.loads((past/'CERTIFICATE.json').read_text('utf8'),parse_float=str)['certified_inputs']
    e,o=x['T4_time_forms_even_odd']['pre_only']
    re=8*R(e)+S(R(N))*R('495e-9')
    ro=8*R(o)+S(R(N))*R('955e-9')
    k,p,beta=568,R('1.09'),R('.46')
    inv=1/p
    h,gap=excess(k)
    A=B=W=sumfees=R(0)
    for j in range(N):
        c=iv.exp(2*R(j*k)/100000)
        assert beta*(p*c-1)<1
        if j>0:
            pair=S(2*j*gap)+(1-inv)*S(h)
            sumfees+=2*g*g*(h/c+c*pair**2/(c-inv)**2)
        A+=c;B+=sumfees*c
        W+=beta*c*c/(1-beta*(p*c-1))/N
    a=max((A+W*U).b,((A+W*V)/lam).b)
    b=(B+W*cost).b
    T=((re**2+ro**2/(1+beta))*a+b/a).b
    tau,D=R('.85'),R('.1')
    eta=iv.exp(-R('.00096')*470)
    K=2*S(eta/R('.09'))
    d0=tau/lam-D
    assert 2*(tau*g-D*K)>1 and g*(tau-d0)>D*K and g/(2-1/lam)>1/(2*d0)
    cap=iv.exp(R('1.5'))*(R('1.37')+R('.007')/R('.6')+R('.034')/R('.36'))+R('6.2')*(8+1/(4*d0))
    assert cap<61
    barrier=(3*D*eta/R('.09')*64*data()[470]).b
    return {k:up(v) for k,v in dict(C=C,U=U,V=V,defect=cost,W=W,A=A,B=B,
             a=a,b=b,prep_dual=T,prep_price=tau*T,cap=cap,barrier=barrier).items()}
def integral():
    assert iv.exp(-R('7.72'))<R('.00045')
    total=0;hits=0
    peak=0.
    digest=sha256()
    for i in range(256):
        path=here/'raw'/('%03d.json'%i)
        line=path.read_bytes().replace(b'\r\n',b'\n')
        digest.update(line)
        row=json.loads(line)
        assert row['seed']=='9039228385026784602310297284318' and row['j']==i and row['n']==65536
        assert len(row['sha'])==64 and row['lower']<0
        total+=row['lower']
        hits+=row['hits']
        peak=max(peak,row['maximum'])
    norm=F('1.273')
    base=(F('7.72')-F(total,1<<44))*61/F('.95')/(1<<24)/norm
    tail=F(9**9,10**10*8**9)*F('2.559')**10
    return dict(sha_rows=digest.hexdigest(),total=total,clipped=hits,peak=peak,
             finite=up(r(base)),tail=up(r(tail)),static=up(r(base+tail)))
def result():
    z=propagation()
    w=integral()
    x=json.loads((past/'CERTIFICATE.json').read_text('utf8'),parse_float=str)['certified_inputs']
    d=(R(w['static'])+R(z['prep_price'])+R(z['barrier'])+R(x['A_mixture_dynamic_upper']))/(1-iv.exp(-R('1.37')))
    U=R(x['A_Dv_multiplier'])*d+R(x['A_log_tail_upper'])
    V=R(x['B_posterior_even_Dv_multiplier'])*d+R(x['B_posterior_sign_multiplier'])*R(x['B_drive_information_upper'])+R(x['B_tail_offset_upper'])
    return dict(propagation=z,integral=w,Dv=up(d),JS_even=up(R('.799')*d),
                A_upper=up(U),B_upper_with_previous_kappa=up(V),
                A_J_upper=up(U+R('1.1e-19')),B_J_upper=up(V+R('1.1e-19')),
                risk_added='0.00045')
if __name__=='__main__':
    print(json.dumps(propagation() if sys.argv[1:]==['--analytic'] else result(),indent=2))
