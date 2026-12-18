"""Independent upper charge from the old static inputs. No sampling or new confidence allocation."""
import csv,sys
from pathlib import Path
from intervals import F,a,b,tau,e,h,H,flat,terminal
from mpmath import iv
here=Path(__file__).resolve().parent
base=here.parent/'a_dynamic'
g3=here.parents[1]/'goal03r3'
sys.path.insert(0,str(g3/'gate_pair'))
import assess as upstream
from cubic import costs
cert=upstream.cert
R=iv.mpf
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def positive(x):return (x+abs(x))/2
def main():
    iv.dps=53
    # Derivative signs and constants. Certify the truncated two-cell optimum without erf().
    eps=rr(e)
    amp=R('.72')
    assert (1-eps)/(2*((1-eps)**2-amp**2))+R(2)/R('2.85')<rr(H)
    assert 5*rr(h)<eps
    assert R('.5')+4*iv.sqrt(R('.0029'))+R('.0029')<amp
    assert R('1.571')**6>=15
    normal0=1/iv.sqrt(2*iv.pi)
    def inside(t):
        u=t
        s=R(0)
        for i in range(66):
            s+=u/(2*i+1)
            u*=-t*t/(2*(i+1))
        # n=65 is the last, negative term. Remaining terms decrease.
        return 2*normal0*s
    p=inside(R('2.5'))
    q=inside(R(3))
    d=normal0*iv.exp(-R(25)/8)
    residual=q*(p-5*d-4*(normal0-d)**2/p)
    print('minimum binary mark',residual.a)
    assert residual>R('.309876')
    # Current bounded A and B tests.
    L=R('1.37')
    gamma=R('.30')
    lam=1/(iv.exp(L)-1)
    alpha=1+lam
    t=R('1.74')
    cosh=(iv.exp(t)+iv.exp(-t))/2
    V=iv.sqrt(1+2*lam+(lam*cosh)**2)-lam*cosh
    zT=iv.log((lam+V*iv.exp(t))/alpha)
    assert zT>(L+gamma)/2 and gamma>iv.log(R('1.05')/R('.95'))/2
    f=1-iv.exp(-L-gamma)
    assert f*(1+eps)<1 and 2*L*f>L+gamma
    print('zT, q, permitted charge multiplier',zT.a,f.b,(f*(1+eps)).b)
    # One candidate is enough. Select theta=.024 and reconstruct the static product.
    theta=R('.024')
    cutoff=theta*R('.99')
    with (g3/'gate_pair/products.csv').open() as stream:rows=list(csv.reader(stream))
    assert [int(line[0]) for line in rows]==list(range(96))
    assert all(len(line)==25 and sum(map(int,line[15:21]))==4096 for line in rows)
    Ls=[sum(int(row[k]) for row in rows) for k in (5,6)]
    w,t0=cert.correction()
    joint=(iv.exp(R(Ls[0])/10**13)+iv.exp(R(Ls[1])/10**13))/2
    central=theta*w*(1-iv.exp((iv.log(joint)-16)/(96*4096)))+cutoff*t0
    with (g3/'gate_soft/spheres.csv').open() as stream:
        inp=csv.reader(stream)
        radii=[int(s[1:]) for s in next(inp)[4:]]
        table=list(inp)
    assert len(table)==96
    supports=[max(int(r[j+4]) for r in table) for j in range(len(radii))]
    def height(l):
        x=f*R(l)/10**6
        return positive((x+L+gamma-abs(x-L-gamma))/2-cutoff)
    tail=R(0)
    radii_used=[]
    for j,k in zip(cert.levels,cert.levels[1:]+(2740000,)):
        r=max(r for r,v in zip(radii,supports) if v<j)
        radii_used.append(r)
        tail+=(height(k)-height(j))*cert.pi_tail(r)
    assert radii_used[0]==6
    flag=cert.pi_tail(6)
    bad=R('4e-9')
    fee=16*(central+tail+(L+gamma)*bad)
    print('radii',*radii_used)
    print('product and clipped hinge, 16-step fee',central.b,tail.b,fee.b)
    assert fee<R('.000143696729636')
    # Rebuild the original affine pricing map by direct evaluation on the three basis inputs.
    M,G=upstream.inputs()
    U=R('.00042')*M+R('1.8')*G
    norm=costs()
    assert norm<R('26.364')
    common=R(0);cross=R(0)
    for step in range(27,43):
        v=upstream.m.price.shift(step)
        common+=R('3.37')*v**4/16000
        cross+=R('.000005')*norm*v*v
    def affine(x,y):
        u=R(x);v=R(y);heat=R(0)
        for _ in range(16):
            v0=rr(a)*u+rr(b)*v+G/(4*rr(b))
            heat+=v0+(1+rr(tau))*U
            u+=R('2.055')*M
            v+=12*v0+6*R('2.055')*U
        return heat+(u/R('.12')+R('.12'))*cross/2+3*common+fee
    charge=affine(0,0)
    assert affine(1,0)-charge<R('.007') and affine(0,1)-charge<R('.034')
    assert charge<R('.000248207265342')
    lines=(base/'counts.txt').read_text('utf8').splitlines()
    rows=[r.split() for r in lines if r.startswith('block ')]
    assert [int(r[1]) for r in rows]==list(range(16)) and len(set(r[3] for r in rows))==16
    n=2**18
    total=list(map(int,lines[-2].split()[1:]))
    probs=list(map(int,lines[-1].split()[1:]))
    assert len(probs)==len(flat)==len(total)==11
    for j,(k,x) in enumerate(zip(total,probs)):
        assert sum(int(r[j+7]) for r in rows)==k
        p=R(x)/10**9
        assert 0<p<R(k)/n
        bound=k*iv.log(R(k)/(n*p))+(n-k)*iv.log(R(n-k)/(n*(1-p)))
        assert bound>32
    base_cost=sum(x*y for x,y in zip(flat,probs))
    inc=[z-y for y,z in zip(flat,terminal)]
    assert min(inc)>=0
    charge0=16*(R(base_cost)/10**18-bad*max(flat)/10**9)
    charge1=R(sum(x*y for x,y in zip(inc,probs)))/10**18-(bad+flag)*max(inc)/10**9
    print('undiscounted charge and two credits',charge.b,charge0.a,charge1.a)
    dy=charge-charge0-charge1
    print('dynamic upper and bounded joint support',dy.b,(R('.000775002302942')-alpha*(R('.000262754')-dy)).b)
    assert dy<R('.000246311886274')
    assert R('.000775002302942')-alpha*(R('.000262754')-dy)<R('.000752958775472')
    print('no new stochastic events')
if __name__=='__main__':
    assert __debug__
    main()
