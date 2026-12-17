"""B pre-step drift and two camera fees. No old calendar/payments, no observations."""
from pathlib import Path
from fractions import Fraction as F
import sys
import clock_inputs as S
from clock_inputs import rr,iv,R,root,grid_up,seed,cdf,step
from mpmath.libmp import to_rational
def start(mode):
    S.setup(mode)
    sys.path.insert(0,str(root/'pupil/audit'))
    import coupled
    import drift,secondary,secant,hit
    global D,H,T,C,X
    D,H,T,C=drift,hit,secant,coupled
    X=secondary
    iv.dps=46
    assert D.grid is S.grid
    S.check()
def W2():
    # Stronger than the trivial e^(2 lambda). Use only 273, 306 and 338.
    v=iv.exp(R('.54'))
    for k in range(27,224):
        p=S.c18.probability(F(k,100))
        assert p<F('.5')
        z=seed(2*p)-5
        assert cdf(z)>=rr(p)
        b=R(k+1)/100
        v+=iv.exp(2*b)*D.tail(z-grid_up(2*iv.sqrt(2*b)))/50
    assert v<2
    return v.b
def projected(p,stop,age=0):
    # For sign-invariant events with passive probability <=p.
    # Drop the old subtractions based on the 053 calendar parity estimates.
    p=min(R(1),p.b)
    r=iv.sqrt(p/2)
    K,U=D.arrays(stop,age)
    k,f=D.clock_calls(stop,age)[int((K*float(r.b)+U).argmin())]
    a=(k*r+f)**2+p/2
    z=D.z2(p)
    t=R(stop)/100
    v=grid_up(2*iv.sqrt(2*t))
    assert R(v-3)/step<=2*iv.sqrt(2*t)
    b=iv.exp(2*t)*(D.tail(z-v)+D.tail(z+v-3))
    return min(a.b,b.b,R(2))
def fee():
    L=F('2.24')
    ph=H.prob(64,L)
    assert ph<R('2.638e-9')
    v=W2()
    # Re-evaluate the same shell bound as hit.passive with the new norm.
    from math import prod
    def change(n,p):
        dims,q=H.dims,H.q
        sqrt,h=H.sqrt,H.h
        x=[H.radial(d,p)/sqrt(R(t)) for d,t in zip(dims,q)]
        a=sqrt(24*H.H(p//4))
        g=[sqrt((d+p-2)*t+d*(p-1)*a/2) for d,t in zip(dims,q)]
        f=[R('.04')*sqrt(R(d))*H.H(p) for d in dims]
        b=[h*(u+w)+sqrt(2*h*d) for u,w,d in zip(g,f,dims)]
        y=R(0)
        for i in range(3):
            j,k=(i+1)%3,(i+2)%3
            y+=H.weights[i]*(x[j]*x[k]*b[i]+x[i]*(x[j]*b[k]+b[j]*x[k]+b[j]*b[k]))
        return y*sum(H.prob(n+k,L)**(1-R(6)/p)*v**(R(3)/p)
                     for k in range(1,5))/(24*sqrt(R(2))*h)
    correction=sum(change(n,120 if n<60 else 108) for n in (48,52,56,60))/16
    m=R('.48')
    tail=T.option_tail(24,m)
    early=T.arc(20)**2*H.prob(64,F('.85'))**R('.8')*projected(rr(S.c18.probability(F('.85'))),224)**R('.1')
    loss=correction+(2*m*ph+tail)/(4*H.h)
    debit=m*m*ph+early
    print('W second, main hit, change, camera tail, early fee',*map(lambda z:float(z.b),(v,ph,correction,tail,early)),flush=True)
    return [loss.b,debit.b]
def ceil16(x):
    y=F(*to_rational(x._mpi_[1]))
    return -(-y.numerator*10**16//y.denominator)
def receipts(verbose=True):
    # The only imported pricing step with an old static shortcut; replace it.
    X.price=projected
    a=fee()
    r=[]
    for n in range(48,64):
        x=X.revised(85,False,6,age=n)[n%4].b
        if verbose:print('age, upper',n,x,flush=True)
        r.append(x)
    S.check()
    return [ceil16(y) for y in r+a]
if __name__=='__main__':
    start(sys.argv[1])
    print('drift and fees up in 1e-16',*receipts())
