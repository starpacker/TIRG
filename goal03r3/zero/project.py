"""Deterministic reverse-innovation prices. Same stopped law in each prefix."""
import sys
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'goal03r18'))
import clock
from clock import iv,R
import bounds

def audit():
    for n,u in [(16,'.061'),(32,'.126'),(48,'.198'),(64,'.306')]:
        if n<=32:
            y=list(clock.transfer(n))[-1][1]**2
            for j in range(480,300*64//n,10):
                p=clock.probability(F(j,100))
                z=clock.quantile(p/2)
                y=clock.layer(y,R(n*j)/6400,R(n*(j+10))/6400,z)
        elif n==48:
            y=list(clock.transfer(n))[2][1]**2
        else:
            y=next(clock.transfer(n))[1]**2
        print('prefix, cap 3, even radius',n,iv.sqrt(y).b)
        assert iv.sqrt(y)<R(u)
    p=clock.probability(F(224,100))
    assert clock.rr(p)<R('1e-14')
    p=clock.probability(F(3))
    assert clock.mills(clock.quantile(p)-iv.sqrt(6),18)<R('2.19e-10')

def default():
    return [R(0)]+[R(x) for x in ('.061','.126','.198','.306') for _ in range(16)]

def projection(u=None,verbose=True,price='.001771',entropy=True):
    # u[0..64] bounds ||U_j-1||_2 for the SAME cap on the physical clock.
    if u is None:
        u=default()
    assert len(u)==65
    v2=[x**2+1-iv.exp(-2*R(price)*j) for j,x in enumerate(u)]
    sigma,tau,omega=map(R,['.262','.145','.051'])
    mu,noise,eps=map(R,['2.2808','.3044','.001'])
    scale=R('.00245')
    rad=[R(0)]
    pay=[R(0)]
    extra=[]
    for n in range(1,65):
        coeff=[scale*(n-j-R('.5')) for j in range(n)]
        gain=sum((1-c)*mu-(1+c)*noise*u[j]-eps for j,c in enumerate(coeff))
        gain-=2*sigma*sum(rad)
        gain-=(sigma+tau+2*omega)*iv.sqrt(v2[n]-pay[-1])
        gain-=iv.sqrt(sum((2*tau+4*c*omega)**2 for c in coeff)*v2[n])
        assert gain>0
        ss=sum((1+c)**2 for c in coeff)
        deduct=R('.0005')*gain**2/ss
        assert deduct>pay[-1]
        pay.append(deduct)
        rad.append(iv.sqrt(v2[n]-deduct))
        if n==48 and entropy:
            # Projection into reverse Gaussian surprises for an entropy deduction.
            s=R('.038')
            w=s*(1+max(coeff))
            mgf=R('.5')+w*iv.sqrt(30)*iv.exp(w*w)/6
            # Clip at 10. L? error below 1e-9 per term.
            assert 2*(10+R('.1'))*iv.exp(-50)/iv.sqrt(2*iv.pi)<R('1e-18')
            score=iv.sqrt(R('.0005'))*gain-(R('1e-9')+40*R('2.19e-10'))*sum(1+c for c in coeff)
            extra=s*score-mgf*s*s*ss
            if verbose: print('48 reverse-entropy credit',extra.a)
        if verbose and n in (1,8,16,24,32,36,40,48,52,56,60,64):
            print('n, V2 upper, deduct lower, projected RMS upper',
                  n,float(v2[n].b),float(pay[n].a),float(rad[n].b))
    return pay,rad,extra

def calendar(verbose=True):
    # Only with the additional prefix event at cap 2.24, ../clock/prefix.py.
    # The true entropy credit above still uses cap 3 and the old common event.
    return projection([R('.2287')*j/64 for j in range(65)],verbose,R('.11046')/64,False)[:2]

def sharp(verbose=True):
    import csv
    with (root/'goal03r3/clock/prefix.csv').open() as f:
        rows=list(csv.reader(f))[1:]
    assert len(rows)==64
    u=[R('0')]
    for j,(n,x,y) in enumerate(rows,1):
        assert j==int(n) and int(x)<22870000*j/64
        u.append(R(int(x))/10**8)
    return projection(u,verbose,R('.11046')/64,False)[:2]

if __name__=='__main__':
    bounds.static()
    bounds.field()
    if '--full' in sys.argv:
        audit()
    pay,rad,extra=projection()
    print('48, 64 credits',pay[48].a,pay[64].a)
    print('64 projected on last 16 steps',iv.sqrt(R('.545')**2-pay[48]).b)
    print('improved sign entropy',((R('.163401822')-extra)/12).b)
    print('With ../clock/prefix.py, cap 2.24')
    pay,rad=calendar()
    print('64 projected on last 16 steps, cap 2.24',iv.sqrt(R('.50053')**2-pay[48]).b)
    print('With ../clock/prefix.csv, cap 2.24')
    pay,rad=sharp()
    print('64 projected on last 16 steps, cap 2.24',iv.sqrt(R('.500514')**2-pay[48]).b)
