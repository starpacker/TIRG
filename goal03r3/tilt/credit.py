"""Static lower bound on the true warmup zero mode, plus a separate entropy credit."""
import csv
from collections import defaultdict
from itertools import product
from pathlib import Path
from mpmath import iv

R=iv.mpf
iv.dps=42
base=Path(__file__).resolve().parents[1]
N=48

def zero_variance():
    """Five outward-rounded covariance recursions as in research023."""
    T=10**15
    def up(a,b):
        return (a+b-1)//b
    q={(x,y,z):1+9*(x*x+y*y+z*z)
       for x,y,z in product(range(-3,4),repeat=3) if x*x+y*y+z*z<=9}
    pair=defaultdict(int)
    for i,p in q.items():
        for j,r in q.items():
            pair[tuple(a+b for a,b in zip(i,j))]+=up(T,p*r)
    d={i:T for i in q}
    for _ in range(5):
        hi=sum(up(d[i],p) for i,p in q.items())
        lo=sum(2*T*T//(2*T*p+hi) for p in q.values())
        new={}
        for i,p in q.items():
            y=sum(up(d[j]*pair[tuple(a-b for a,b in zip(i,j))],T*r) for j,r in q.items())
            den=2*p*T+lo
            new[i]=min(d[i],up(2*p*T*T,den)+up(2*p*T*T*y,3*den**2))
        d=new
    v=R(d[(0,0,0)])/T
    assert v<R('.395551')
    return v

def cumulant(t,rad,hit):
    """Upper bound on the true mean of the conditional log mgf."""
    assert 0<t<R('.05')
    z=t*t
    rem=iv.sqrt((iv.exp(z)-iv.exp(-z))/2-z)
    return z/2+2*rem*(rad*iv.sqrt(R('.008767'))+2*hit)

def inputs(sharp=False):
    if sharp:
        with (base/'clock/prefix.csv').open() as f:
            data=list(csv.reader(f))[1:]
        assert [int(row[0]) for row in data]==list(range(1,65))
        u=[R(0)]+[R(int(row[1]))/10**8 for row in data]
        mean,hit=R('.11046')/64,R('2.638e-9')
    else:
        u=[R(0)]+[R(x) for x in ('.061','.126','.198','.306') for _ in range(16)]
        mean,hit=R('.001771'),R('2.19e-10')
    v2=[x*x+1-iv.exp(-2*j*mean) for j,x in enumerate(u)]
    return u,v2,hit

def credits(sharp=False,lam=None,s=None,verbose=False):
    """Default cap 3. sharp=True requires the separate prefix event with cap 2.24."""
    if lam is None: lam='.2265' if sharp else '.2232'
    if s is None: s='.0399' if sharp else '.03925'
    lam,s=R(lam),R(s)
    assert 0<lam and 0<s
    u,v2,hit=inputs(sharp)
    a,h=R('2.45'),R('.001')
    sigma,tau,omega=R('.262'),R('.145'),R('.051')
    mu,sd,eps=R('2.2808'),R('.3044'),R('.001')
    assert iv.sqrt(1+R('.306')**2)*(41*R('1e-14'))**R('.25')<eps
    # Reconstruct G_m and D_m as in zero/project.py.
    rad=[R(0)]
    pay=R(0)
    for m in range(1,N+1):
        b=[a*h*(m-j-R('.5')) for j in range(m)]
        gain=sum((1-x)*mu-(1+x)*sd*u[j]-eps for j,x in enumerate(b))
        gain-=2*sigma*sum(rad)+(sigma+tau+2*omega)*iv.sqrt(v2[m]-pay)
        gain-=iv.sqrt(sum((2*tau+4*omega*x)**2 for x in b)*v2[m])
        assert gain>0
        pay=h*gain**2/(2*sum((1+x)**2 for x in b))
        rad.append(iv.sqrt(v2[m]-pay))
    score=iv.sqrt(h/2)*gain-(R('1e-9')+40*hit)*sum(1+x for x in b)
    reverse=s*score-sum(cumulant(s*(1+x),rad[j],hit) for j,x in enumerate(b,1))
    # Gate shift in L2(pi), after multiplication by f0.
    t=R('.246')
    tail=R('.0004')*123*125*iv.exp(-250*t)*(1-2*t)**(R(-127)/2)
    # E[Z^2 exp(t Z)] = 123*125*(1-2t)^(-127/2).
    shift=iv.sqrt((5*R('.00182'))**2+tail)
    assert shift<R('.010')
    p=iv.sqrt(R('.008767')/2)
    residual=sigma+a*h*(iv.sqrt(1+R('3.36944')/2)/2+2*omega)
    w=[(1-a*h)**(N-1-j) for j in range(N)]
    def gate(j):
        value=mu*(1-p-u[j]*p)-sd*(p+u[j])
        return value-eps-iv.sqrt(1+u[j]**2+v2[j])*shift
    M=h*sum(x*(gate(j)-residual*rad[j]) for j,x in enumerate(w))
    M-=h*(tau+2*omega)*iv.sqrt(v2[N]*sum(x*x for x in w))
    clipped=M-12*hit-rad[N]*iv.sqrt(4*iv.exp(-18)/(6**3*iv.sqrt(2*iv.pi)))
    assert clipped>0
    z=lam**2/2
    v=zero_variance()
    norm=iv.log(1+v*z+(v*v+2*v)*lam**4/24+iv.exp(z)-1-z-z*z/2)
    tilt=lam*clipped-norm
    if verbose:
        print('cap', '2.24' if sharp else '3')
        for name,val in [('gate discrepancy',shift),('D48',pay),('M48',M),
                         ('clipped lower',clipped),('log normalizer upper',norm),
                         ('tilt',tilt),('reverse',reverse),('total',tilt+reverse),
                         ('kappa upper',(R('.163401822')-tilt-reverse)/12)]:
            print(name,val)
    return clipped,tilt,reverse

if __name__=='__main__':
    for sharp in (False,True):
        credits(sharp,verbose=True)
