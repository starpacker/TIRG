"""Observed-likelihood tilt of the triggered comparison. No new sampling."""
from occupancy import *
L=R('3.33')
lam=1/(iv.exp(L)-1)
a0=1+lam
T=R('1.61')
C=R('4.0951')
w,u,v=map(R,('.438413','1.559972','3.041501'))
def phi(z):return z-1+iv.exp(-z) if z>0 else R(0)
def tilt(t):
    b=lam*(iv.exp(t)+iv.exp(-t))/2
    return iv.sqrt(1+2*lam+b*b)-b
def protect():
    # Trigger envelope G(s)=min(s,log[a/(lambda+v_T exp(-s))]).
    # G(s) <= L[1-exp(-2s)] by the split at 3.
    b=tilt(T)
    assert L*(1-iv.exp(-6))>3
    assert iv.log(1+b/lam)>L*iv.exp(-3)
    # G(s) <= L/L0 f_0(s) by the split at T.
    L0=R('2.521')
    old=1/(iv.exp(L0)-1)
    z=iv.exp(-T)/old
    assert (L/L0)*(L0-iv.log(1+z))>T
    assert (1+z)**(L/L0)<1+z*b*old/lam
    for r,t in [(R('.601'),R(31)/32),(R('.528'),R(4)/5)]:
        assert r*L*(1+(2*L)**(-t))<R('.72')*8*R('.403')
    assert R('.21')*L/L0<R('.72')*R('.403')
    t=R('4.4')
    tail=iv.exp(-t*t/2)/iv.sqrt(2*iv.pi)/t
    assert (R('.016')*tail+R('131e-9'))*L/L0+2*L*R('4e-9')<R('322e-9')
    assert R('.036')<lam<R('.038') and T<R(2)
    assert (iv.exp(R('.5'))+1)/(iv.exp(R('.5'))-1)<C
    assert C*(1-iv.exp(-R(4)))>1+w*u+(1-w)*v
    # Original, untilted H must be nonnegative at the start of the far tail.
    x=R(8)
    assert C*(1-iv.exp(-x/2))**2+w*phi(x-u)+(1-w)*phi(x-v)>x*(1-iv.exp(-x))
    m=R(1)
    for i in range(500,4001):
        x=R(i)/500
        F=w*phi(x-u)+(1-w)*phi(x-v)
        b=tilt(min(x/2,T))
        q=iv.exp(-x/2)
        d=1+q*q-2*q*b
        gap=C*d+F-x*(1-q*q)
        m=min(gap,m)
        assert gap>R('.00001')
    # H'' <=20 on intervals split at 2T. Curvature costs at most .00001.
    print('minimum grid margin',m.a)
def amplified():
    raw=R('.00185556')*(1-iv.exp(-R('3.34')))
    return a0*(1-iv.exp(-raw))

def joint(kappa=R('.006004238')):
    # Information in the original positive-sign B movie.
    import json
    M=R('.9542')
    x=1/iv.sqrt(2)
    assert iv.log((1+x)/(1-x))<2*T
    assert (x*iv.log((1+x)/(1-x))+iv.log(1-x*x))/2<M*(1-iv.sqrt(1-x*x))
    ratio=1+2*lam/(1+lam*iv.sqrt(2)+iv.sqrt(1+2*lam+2*lam**2))
    assert M*ratio>R('.988') and R('.966')*ratio>1
    lines=json.loads((base/'label/report.json').read_text())['js_lines']
    best=R(1)
    for i,(m,b) in lines.items():
        z=R(int(i))/100
        q=iv.exp(-z)
        m0=z*(1-q)/((1+q)*iv.log(2/(1+q))-z*q)
        if m0>R('5.49') and m0<R(m):
            best=min(best,R(m)/R('.99996')*(kappa+M*amplified())+R(b))
    print('direction KL B',kappa.b,best.b)
    return best

def certify():
    protect()
    # research283 before the former 1/(1-exp(-3.34)) conversion.
    ub=amplified()
    print('trigger scale, strengthened discrepancy',L.b,ub.b)
    total=C*ub
    for q,x,b,h,t,i in [(w,u,'.2425','.1032','.2305',930),(1-w,v,'.3456','.1756','.3456',4675)]:
        k=x-R(b)
        f=front(k,F(t))
        g=back(k,F(b),R(h),i)
        total+=q*((1+R(h))*f+g)
    print('direction KL A',total.b)
    return total
if __name__=='__main__':
    certify()
    joint()
    joint(R('.007306413'))

