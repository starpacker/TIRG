"""Exact Gaussian contraction budget for one all-accepted reference. No generated paths."""
from itertools import product
from fractions import Fraction as R
from mpmath import iv
from math import factorial,lcm
iv.dps=55
def ivq(x):
    r=R(x)
    return iv.mpf(r.numerator)/r.denominator
def scaled(c):
    d=lcm(*(i.denominator for i in c.values()))
    return d,{k:int(v*d) for k,v in c.items()}
def conv(x,y,clip=None):
    a,u=scaled(x);b,v=scaled(y)
    z={}
    for (i,j,k),h in u.items():
        for (l,m,n),w in v.items():
            s=i+l,j+m,k+n
            if clip is not None and s not in clip:continue
            z[s]=z.get(s,0)+h*w
    return {k:R(v,a*b) for k,v in z.items()}
def dot(x,y):
    return sum(v*y[k] for k,v in x.items())
modes=[k for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9]
assert len(modes)==123
Q={k:1+9*sum(i*i for i in k) for k in modes}
def static(shift=2):
    h=R(1,1000);g=R(1,50)
    w={k:Q[k]+shift for k in modes}
    a={k:1-h*z for k,z in w.items()}
    c={k:1/(z*(1-h*z/2)) for k,z in w.items()}
    assert min(a.values())>0 and max(a.values())<1
    e={k:a[k]*z for k,z in c.items()}
    C=sum(c.values());U=dot(c,Q)
    chi={k:R(1) for k in modes}
    cc=conv(c,c)
    radius=conv(cc,chi,Q)
    f=(U-C)**2
    for k in modes:
        for v in modes:
            if tuple(i+j for i,j in zip(k,v)) in Q:
                f+=2*c[k]*c[v]*(9*sum(i*j for i,j in zip(k,v)))**2
    B=(C/2-shift)**2*C+dot(c,radius)/6+g*g*f
    A2={k:q*q+q*C+U+3*C*C/4+radius[k]/2 for k,q in Q.items()}
    L2=4*sum(z*z*(c[k]**2-e[k]**2) for k,z in A2.items())
    def tensors(v):
        p={k:z*Q[k] for k,z in v.items()}
        s={k:z*Q[k] for k,z in p.items()}
        vv=conv(v,v)
        pv=conv(p,v)
        sv=conv(s,v)
        fourth=(4*dot(sv,vv)+12*dot(pv,pv)+40*C*dot(pv,vv)+25*C*C*dot(vv,vv))/3
        t=conv(vv,v,Q)
        sixth=R(2*720,36**2)*dot(t,t)
        return fourth,sixth
    y=tensors(c);z=tensors(e)
    L4=y[0]-z[0]
    L6=y[1]-z[1]
    plus={k:2*(c[k]+e[k]) for k in modes}
    d={k:2*(c[k]-e[k]) for k in modes}
    T=(9*sum(d.values())**2*dot(plus,d)+6*dot(plus,conv(conv(d,d),d,Q)))/24**2
    D2=T+h*h*(L2+L4+L6)/16
    # Explicit rational choice for (D+t)^2/(4t).
    t=R(129,1000)
    v=R(19,5)
    initial=ivq((U-123)/2+C*C/8+v*v/24)
    initial-=sum(iv.log(ivq((Q[k]+v/6)*c[k])) for k in modes)/2
    drift=16*h*B
    gate=16*(D2+t*t)/t
    H=initial+ivq(drift+gate)
    print('shift, t, initial upper, drift, gate upper',shift,t,float(initial.b),float(drift),float(gate))
    print('D second moment parts',*[float(k) for k in (T,L2*h*h/16,L4*h*h/16,L6*h*h/16)])
    print('D2 upper, H mean upper, exp(mean upper)',float(D2),H,iv.exp(H))
    assert D2<R(17,1000) and H<ivq('5.4')
def factor(lam,n):
    assert n%2==0 and n>=0 and lam>0
    cost=iv.exp(lam)/ivq(sum(R(lam**i,factorial(i)) for i in range(n+1)))
    rho=ivq('.25')
    gap=(1+rho)**2*(iv.exp(-lam)/4+ivq('1.1e-72'))
    print('lambda, degree, factor, E tail, J tail',lam,n,*[float(v.b) for v in (cost,gap,270*gap)])
    return cost,gap
if __name__=='__main__':
    static()
    for n in (16,24,32,40):
        cost,gap=factor(n,n)
        assert cost<2
