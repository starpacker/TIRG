"""Rational check of the two-sign residual and its action-dependent gate price."""
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
# (1000 gamma, 1000 sqrt(L)); None means no action limit.
prices=((370,25),(400,28),(450,31),(500,36),(550,44),(628,None))
C=F('2.4')
E=F('2')
a=F('.00035')
b=F('.0018')
beta=F('2.025')
alpha=F('1.55')
e=F('.00115')
def one(v,w,g,r):
    assert 0<=v<w<=1
    u=g/1000
    z=max(0,w*w+w-u)
    hp=max(0,1-v*v-u,1+w-2*u)
    hm=max(0,1-v*v-u)
    dp=8*(2*u-max(0,1+w-2*u)/2)
    dm=8*(2*u-max(0,1+w-2*v*v-2*u)/2)
    assert dp>0 and dm>0
    c=F(4,3)
    pa=((c+alpha*hp)**2+4*z)/dp+(c+alpha*hm)**2/dm
    pb=beta*(hp*(hp+c/alpha)/dp+hm*(hm+c/alpha)/dm)
    V=2*z*z/dp
    d=v*v/(1-F('.4')*v*v)
    if r is None:
        pb+=20*hp*hp/dp
        return pa<=C and pb<=E and F('1.1')*V<=d-v*v
    k=F(r,1000)
    L=k*k
    assert L>=a
    pu=2*z*hp*F('1.414214')/dp
    # alpha(T) = T V + (pa-C)+ T^2 + (pb-E)+ e^2/2 + pu sqrt(T)e
    f=V+max(0,pa-C)*L+pu*e/(2*k)
    c0=max(0,pb-E)*e*e/2+pu*e*k/2
    if c0==0 and f<=d-v*v:
        return True
    # Maximise T*(u^2+f)-(T-a)_+^2/(4b) on [0,L].
    p=w*w+f
    y=min(L,a+2*b*p)
    return c0+y*p-(y-a)**2/(4*b)<=a*d+b*d*d
def verify():
    assert F('.53')*4*F('1.04')**3<alpha**2
    assert 2+F('1.06')*26**3*e*e<beta
    assert F('1.414214')**2>2
    from mpmath import iv
    assert iv.exp(iv.mpf('.116'))-1-iv.mpf('.116')<iv.mpf('.53')*iv.mpf('.116')**2
    for gamma,r in prices:
        count=0
        # Refine a cell by bisection only if its interval test is inconclusive.
        todo=[(F(0),F(1))]
        while todo:
            v,w=todo.pop()
            if w-v<=F(1,256) and one(v,w,F(gamma),r):
                count+=1
                continue
            assert w-v>F(1,65536),(gamma,r,float(v),float(w))
            x=(v+w)/2
            todo.extend([(v,x),(x,w)])
        print('price, limit root, certified intervals',gamma,r,count)
if __name__=='__main__':
    assert __debug__
    verify()
