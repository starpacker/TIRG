"""One-configuration tilted partition by weighted reverse entropy, no draws."""
from pathlib import Path
from capacity import *
from math import ceil,factorial
import json,sys
from mpmath import iv
iv.dps=55
def up(x,dp=24):
    d=10**dp
    return F(-(-x.numerator*d//x.denominator),d)
def root(x,d=2):
    s=10**39
    a=0;c=1
    while c**d<x*s**d:c*=2
    while a+1<c:
        t=(a+c)//2
        if t**d>=x*s**d:c=t
        else:a=t
    assert (c-1)**d<x*s**d<=c**d
    return F(c,s)
def txt(x,dp=24):
    n=ceil(x*10**dp)
    return str(n//10**dp)+'.'+str(n%10**dp).zfill(dp)
def ivf(x):return iv.mpf(x.numerator)/x.denominator
def exp(x):
    assert 0<=x<12
    v=sum(x**i/factorial(i) for i in range(90))
    return up(v+x**90/factorial(90)/(1-x/91))
def verify():
    J={i:a(O,i,i)for i in wave}
    alpha=sum((F('.02')*K[i]-J[i])/Q[i] for i in wave)
    assert alpha==sum(F('.04')*K[i]/(2*K[i]+3*m)for i in wave)
    mean=((m-1)*V-b*b)/2-(b**4+6*b*b*V+3*V**2)/24+alpha*b
    assert mean>0
    E={i:K[i]+2*b*J[i]-8*J[i]**2 for i in wave if i!=O}
    assert all(K[i]<=e<82 for i,e in E.items())
    cg=2*max(J[i]/E[i] for i in E)
    cperp=Counter()
    for i,j in product(wave,repeat=2):
        h=neg(add(i,j))
        if h not in Q:continue
        t=a(i,j,h)
        raw=F(K[i]+K[j]-K[h],100)
        cor=((K[i]-K[h])*Q[i]+(K[j]-K[h])*Q[j])/(50*(Q[i]+Q[j]+Q[h]))
        assert t==raw-cor
        if i!=O and j!=O and h!=O:
            cperp[h]+=4*(t-J[i]-J[j])**2/(E[i]*E[j])
    coeff=F('.112113')
    assert 40*cg**2+max(cperp.values())<coeff**2 and 82*coeff<F('10.25')
    lm=ivf(5*b*b/40/(1-5/(20*m)))
    for i,q in Q.items():
        w=F(1,40)if i==O else F(1)
        lm-=iv.log(ivf(1-10*w/q))/2
    assert lm<iv.mpf('19.827')
    return mean,coeff
def rates(R):
    x=F(19827,1000)-5*R**2
    # Explicit common outward exponential tail.
    t=F(1,10**(45 if R==5 else 69 if R==6 else 130))
    assert iv.exp(ivf(x))<ivf(t)
    k=F('10.25')
    mu=F('1.1807880010842570')
    return dict(mu_gradient=k*R**2*root(mu*t,4),gamma_gradient=k*R**2*root(t),gamma_phi=k*R**3*t/2)
def build():
    mean,coeff=verify()
    d=costs()
    data=dict(mean_lower=txt(-up(-mean)),mean_upper=txt(up(mean)))
    for R in [5,6,8]:
        c=1-R*coeff
        q=rates(R)
        P=up(sum(sum(d[i])/(1+c*K[i])for i in wave))
        logz=up((root(P)+q["gamma_gradient"])**2/2)
        data[str(R)]={k:txt(v,47)for k,v in q.items()}
        data[str(R)].update(kappa=txt(c),trace=txt(P),log_center=txt(logz),center=txt(exp(logz)),raw=txt(exp(logz+up(mean))))
    return data
here=Path(__file__).resolve().parent
def record(name,v):
    f=here/(name+'.json')
    if '--store' in sys.argv:
        with f.open('x')as fp:json.dump(v,fp,indent=1);fp.write('\n')
    else:assert json.loads(f.read_bytes())==v
    print(json.dumps(v,indent=1),flush=True)
if __name__=='__main__':
    assert __debug__
    record('direct',build())
