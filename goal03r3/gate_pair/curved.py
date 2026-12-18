"""A posterior-dependent bound for the nonlinear martingale increment."""
from pair import a,b,alpha,beta,E,prices,e,F
from math import isqrt
C=F('.72')
def root(u):
    assert u>=0
    n=10**9
    v=F(isqrt(u.numerator*n*n//u.denominator)+1,n)
    assert v*v>=u
    return v
def one(v,w,g,r):
    assert 0<=v<w<=1
    u=F(g,1000)
    z=max(F(0),w*w+w-u)
    hp=max(F(0),1-v*v-u,1+w-2*u)
    hm=max(F(0),1-v*v-u)
    dp=8*(2*u-max(F(0),1+w-2*u)/2)
    dm=8*(2*u-max(F(0),1+w-2*v*v-2*u)/2)
    assert dp>0 and dm>0
    L=F('.058') if r is None else F(r,1000)**2
    assert 0<8*L<1
    c=root(min(F(16,9)*(1-v*v/3)**3,8*w*w*(1+w*w)+(8+16*w*w/3)*L))
    attenuation=min(1,(1-v*v)**2/(1-8*L))
    pa=((c+alpha*hp)**2+4*z*attenuation)/dp+(c+alpha*hm)**2/dm
    pb=beta*(hp*(hp+c/alpha)/dp+hm*(hm+c/alpha)/dm)
    V=2*z*z/dp
    d0=v*v/(1-F('.4')*v*v)
    d1=w*w/(1-F('.4')*w*w)
    assert all(isinstance(value,F) for value in (dp,dm,c,pa,pb,V,d0,d1))
    if r is None:
        pb+=20*hp*hp/dp
        return pa<=C and pb<=E and F('1.1')*V<=d0-v*v
    k=F(r,1000)
    pu=2*z*hp*F('1.414214')/dp
    f=V+max(F(0),pa-C)*L+pu*e/(2*k)
    c0=max(F(0),pb-E)*e*e/2+pu*e*k/2
    # Increase V(u)-D(u) before maximizing. D(u)-u^2 increases on [0,1].
    delta=f-(d0-v*v)
    assert d0+delta>=0
    price=c0+delta*(a+b*(2*(d1 if delta>0 else d0)+delta))
    rebate=max(F(0),a+2*b*(d0+delta)-L)**2/(4*b)
    return price<=rebate
def verify():
    assert __debug__
    for g,r in prices:
        todo=[(F(0),F(1))]
        smallest=1;count=0
        while todo:
            v,w=todo.pop()
            if w-v<=F(1,128) and one(v,w,g,r):
                smallest=min(smallest,w-v)
                count+=1
            else:
                assert w-v>F(1,262144),(g,r,float(v))
                x=(v+w)/2
                todo.extend([(v,x),(x,w)])
        print('curvature, price, limit, intervals, min width',g,r,count,smallest)
if __name__=='__main__':verify()
