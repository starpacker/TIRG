"""Adapted reverse entropy in 123 dimensions; Gaussian Hermite powers through degree four."""
from direct import *
@cache
def clock(lam,p):
    assert 0<lam<=1 and 0<=p<=3
    if p==0:return 1/lam
    z=1-lam
    t=F(1,p+1)
    w=F()
    for j in range(700):
        w+=t
        t=up(t*z*(j+2)/(p+j+2),39)
        if t/lam<F(1,10**34):break
    return w+t/lam
def fresh():
    mean,c=verify()
    d=costs()
    v=up(sum(sum(x/((p+1)*Q[i])for p,x in enumerate(v))for i,v in d.items()))
    data=dict(variance=txt(v))
    for R in [5,6,8]:
        lam={i:(1+(1-R*c)*K[i])/Q[i] for i in wave}
        price=[up(sum(d[i][p]*clock(lam[i],p)/Q[i] for i in wave)) for p in range(4)]
        shift=rates(R)['gamma_gradient']
        logz=up((root(sum(price))+shift)**2/2)
        data[str(R)]=dict(terms=list(map(txt,price)),log_center=txt(logz),
                          center=txt(exp(logz)),raw=txt(exp(logz+up(mean))))
    return data
if __name__=='__main__':
    assert __debug__
    record('adapted',fresh())
