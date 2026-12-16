"""Extreme Lp bridge for the additive trial with the centered control."""
import far as old
from trialprice import *
def grad(p):
    v,r=R('1.224'),R('.0151')
    return (R('.348')+iv.sqrt((v+(p-2)*(r+mgf(p,2*v,r)))/2))*R(28)**(R(1)/p)
def avg(p):return grad(p)+R('3.06')*diff(2*p)**2/6
def upi(p):return R(28)**(R(1)/p)*ug(p)
def rp(p):return 1+upi(p)+upi(2*p)**2/2+upi(3*p)**3/6
def rp2(p):return 1+upi(p)+upi(2*p)**2/2
def unit(p):return R(84)*iv.sqrt(R('.002')*(121+p))
def qx(p):return R(28)**(R(1)/p)*iv.sqrt(6701+84*(p-2))
def gategrad(p):return R('.01008')*x4(p)
def df(p):return R('.36')*gradmax(p)
def f_inc(p):return df(2*p)*diff(2*p)+R('12.59')*diff(2*p)**2
def a_inc(p):return R('3.06')*(x4(2*p)*diff(2*p)+diff(2*p)**2/3)
def fy(p):return old.force(p)+f_inc(p)
def lin(p):return G(p)+J(p)
def lin0(p):return G(p)+J(p)/2
@lru_cache(None)
def compute(p,label):
    if label=='zero':return R('7.5')*normdist(p)
    if label=='xi':return iv.sqrt(R('.002'))*normdist(p)
    if label.startswith('P'):return old.polyk(int(label[1]),p)
    if label in ('w','r','s') and p>36:return R('+inf')
    return {'G':G,'J':J,'w':wpi,'r':rp,'s':rp2,'a':avg,'g':grad,
            'S':lin,'B':lin0,'d':gategrad,'F':old.force,'H':H,'D':df,
            'X':qx,'f':f_inc,'A':a_inc,'E':unit,'Y':fy}[label](p)
def price_new(p):
    f=lambda *args:old.product(F(p),tuple(args))
    delta=2*wpi(p)
    passive=f('S','a','r')+f('zero','r')+f('a','g','s')+f('S','d')+R('.832')
    ctrl=2*f('X','f','r')+2*f('X','A','r')+f('E','Y','r')/2+5*f('xi','r')
    active=R(0)
    for j in range(4):
        z='P%d'%j
        v=f(z,'B','F','w')+f(z,'J','F','w')/2+f(z,'r','g','F')+f(z,'d','F')
        if j>=1:v+=(f('P%d'%(j-1),'H','F','F','w')/1000+f('P%d'%(j-1),'D','F','xi','w'))/2
        if j>=2:v+=f('P%d'%(j-2),'D','F','F','w')/2000
        active+=v/(j+1)
    total=delta+(passive+active+R('.94')*ctrl)/1000
    print('p, delta, passive, active, ctrl, total',p,*(float(high(x)) for x in (delta,passive,active,ctrl,total)),flush=True)
    return total
if __name__=='__main__':
    old.exponent=compute
    for p in [8,10,12]:price_new(p)
    old.globalforce=True
    for f in (old.product,compute,old.polyk,old.force):f.cache_clear()
    b=price_new(4)
    print('extra price',float(high(b**2*iv.sqrt(2*prob(F(14))))))
