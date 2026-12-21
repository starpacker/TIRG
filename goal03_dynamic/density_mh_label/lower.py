"""Independent B mean update with the same b_time frozen gate and lag budgets."""
import os,sys,json,math
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
here=Path(__file__).resolve().parent
old=here.parents[1]/'goal03r4_next'
sys.path[:0]=[str(old/'b_time'),str(old.parent)]
import price as prev
assert Path(prev.__file__).resolve()==old/'b_time/price.py'
from mpmath import iv
from mpmath.libmp import to_rational
from fractions import Fraction as F
iv.dps=45
R=iv.mpf
def out(x,sgn=1,d=22):
    f=F(*to_rational(x._mpi_[int(sgn==1)]))
    n=sgn*math.ceil(sgn*f*10**d)
    assert n>=0
    return f'{n//10**d}.{n%10**d:0{d}d}'
sq=iv.sqrt
def product(moment):
    h=R('.55')/64
    C={2:iv.exp(2*h)}
    for j in range(3,73):
        C[j]=iv.exp(j*(j-1)*h)*(R(2)/j)**2*(R(j-2)/(8*j))**(j-2)
    def poly(y):
        return R('1.009')+y+y*y/2+y**3/6+y**4/24
    def rate(y):
        x=poly(y)
        return min((v*x**j).b for j,v in C.items())
    a=rate(R(1))
    b=(C[2]*poly(R(4))**2/R(4)**30).b
    for i in range(100,400):
        b=max(b,(rate(R(i+1)/100)/(R(i)/100)**30).b)
    # F>=.25 on z in [0,.049], d>=-.006||X||^2.
    s=R(500)
    neg2=4/s**2*iv.exp(2*h+6*(R('.3')+s*R('.006'))**2-2-s/4)/R('.62632568')
    return sq(a+moment*b+neg2),a,b,neg2

def compute():
    caps=json.loads((here/'cap.json').read_bytes())
    ct,center,ratio,neg=product(R(caps['moment30_whole']))
    cw=R(caps['symmetric']['8'])
    assert ct<R('.0002')
    p=prev
    d='.55'
    primary=p.receipt()
    assert p.force.probability(d)<F('2e-8')
    data=p.forms.charge((R(839)/10**9,R(1356)/10**9))
    m,y=p.compare()
    radius=p.prior.radius(d,data)
    band,paid=p.prior.band_price(d,radius)
    same=p.prior.proof(d,data,F(4,5))
    z=iv.exp(R(d)/32)
    sigma=sq(p.scale)
    tau=sq(sigma)
    sameclip=cw*sq(R('.002307456')**2+R('.002315679')**2)
    near,far=p.lag_terms(d,radius,ct)
    u0=(z-1)*sum(radius(i)**2 for i in range(48,63))
    sn=sum(radius(i)**2 for i in range(49,64))
    pre=(z**48-1)/(z-1)
    u1=min((pre*sum(p.hull(data,t,q) for q in (0,1))+sn/(pre*p.rr(t))).b for t in p.prior.times)
    u=min((u0+u1).b,(u0+radius(48)**2+2*sq(sn*sum(data[F(1)]))).b)
    a=sq(u)+ct*sq(R(22)/3)
    b=z*sq(band-paid)
    assert y**2<R(4)/9*b*b*m**2/(a*a+R(2)/3*b*b)
    joint=a*sq(m*m-R('1.5')*y**2)+b*y
    zero=z*sq(paid*2/3)*p.old.cross(m)
    mart=tau*sq(R(56))/16*(joint+zero)
    charges=dict(same=sigma*same,sameclip=sigma*sameclip,near=sigma*near,far=sigma*far,
                 mart=mart,transfer=R('1.899925e-6'))
    mu=(primary-sum(charges.values()))/250
    assert mu>R('9.0156193733e-6')
    M=R(json.loads((here.parent/'density_mh_focus/checked.json').read_bytes())['B_second'])
    assert R('.48')*mu<M
    x=mu**2/M
    low=2*sum(x**j/(2*j-1) for j in range(1,6))
    p.prior.rebase.guard()
    return dict(cw=out(cw),ct=out(ct),center=out(center,1,32),ratio=out(ratio,1,32),
                negative=out(neg,1,40),primary=out(primary,-1),
                charges={k:out(v) for k,v in charges.items()},
                B_mean_lower=out(mu,-1),B_second=out(M),B_lower=out(low,-1))
if __name__=='__main__':
    assert __debug__
    obj=compute()
    print(json.dumps(obj,indent=2))
    p=here/'lower.json'
    if sys.argv[1:]==['--write']:
        with p.open('x',encoding='ascii') as f:json.dump(obj,f,indent=2);f.write('\n')
    else:assert obj==json.loads(p.read_bytes())
