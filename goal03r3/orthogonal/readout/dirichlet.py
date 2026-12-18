"""Lagged passive powers from the frozen linear drift and rejection residuals."""
from pair import M,beta,I,bound,neg,var
from noise import R,iv,sqrt,q,C,P,J,lag,h,alpha,cubic,mu,c
from functools import lru_cache
from mass import n
kappa=R('.008767')
def single(i):return (M[I[i]]/q[i]).b
@lru_cache(None)
def residual(i):
    # The four-norm event is for the shell RMS of D0.
    d4=R(('.442078','.437598','.431617')[i])
    v=2*(1-P.a[i])*sqrt(single(i)/q[i])
    v+=2*h*P.xnorm(i,4)*d4*R(n[i])**R('.25')
    rej=8*h*h*kappa+sqrt(kappa)*(8*h**3*P.gnorm(i,4)**2+h**4*P.gnorm(i,8)**4)
    v+=sqrt(h**4*P.gnorm(i,4)**4+rej)
    return v.b

@lru_cache(None)
def costs(i):
    g4=P.gnorm(i,4);g8=P.gnorm(i,8)
    b=R('4.26')
    # d=Re X*G, E d=1
    sigma=sqrt((2+2*q[i]*single(i)+2*b*sqrt(R(2))/q[i])/4)
    z=(1-alpha[i])/(h*q[i])
    s=(1+24*z**4*iv.exp(-1/z))**R('.25')+P.xnorm(i,8)*cubic(i,8)
    A=h*(2*s+h*g8**2)
    V=4*h*h+A*A
    B=V+4*h*(alpha[i]*P.xnorm(i,4)+h*cubic(i,4))**2
    return sigma.b,V.b,B.b

@lru_cache(None)
def offdiag(j,k,l):
    if not l:return R(0)
    a,u,x=costs(j)
    b,v,y=costs(k)
    # Distinct standard complex increments are independent conditional on x.
    hess=2*h*h*R('4.26')*sqrt(bound(3-j-k))
    product=hess+2*h**3*(a*P.gnorm(k,4)**2+b*P.gnorm(j,4)**2)+h**4*P.gnorm(j,4)**2*P.gnorm(k,4)**2
    miss=sqrt(kappa*(x*y+4*sqrt(x*y*u*v))/2)
    first=(product+miss)/2
    pair=residual(j)*residual(k)
    return min(P.offdiag(j,k,l).b,(l*first+l*(l-1)/2*pair).b)

@lru_cache(None)
def jump(j,k,l):
    if not l:return R(0)
    d2=R(('.224360','.213677','.174759')[k])
    J=3-j-k
    improved=lag.jump(j,k,l)
    a=P.a[k]
    cumulative=sum(a**i for i in range(l))
    # E |x_j|^2 |z_k−x_k|² via P^l x_k.
    residual=2*h*cumulative*d2*sqrt(2/R(q[j]**2*q[k]))
    m=2*(1-a**l)*bound(J)+residual+offdiag(j,k,l)
    return min(improved.b,m.b)

def geom(a,l):
    return sum(a**i for i in range(l))
def drift2(i):
    return R(('.224360','.213677','.174759')[i])
def drift4(i):
    return R(('.442078','.437598','.431617')[i])*R(n[i])**R('.25')

@lru_cache(None)
def anti(i):
    j,k=(i+1)%3,(i+2)%3
    # Residual on the opposite product X_j conj(X_k), not the static G_i column.
    main=drift4(j)*P.xnorm(k,4)+drift4(k)*P.xnorm(j,4)
    main+=(1-P.a[j])*(1-P.a[k])*sqrt(bound(i))/h+h*P.gnorm(j,4)*P.gnorm(k,4)
    miss=4*kappa+sqrt(kappa)*(2*h*(P.gnorm(j,4)**2+P.gnorm(k,4)**2)
                    +h*h*P.gnorm(j,8)**2*P.gnorm(k,8)**2)
    return (main+sqrt(miss)).b

def polar(i,l,a,B,D):
    j,k=(i+1)%3,(i+2)%3
    u=bound(i)
    # The mixed moment of X_j z_k and X_k z_j is the stationary
    # autocorrelation of the opposite product.
    x,y,z=P.a[j],P.a[k],P.b[i]
    leading=a*a+B*B+D*D+2*B*D*z**l-2*a*(B*y**l+D*x**l)
    assert leading>0
    def residual(j,k):
        return h*geom(P.a[k],l)*drift2(k)*sqrt(2/R(q[j]**2*q[k]))
    shift=2*B*D*h*geom(z,l)*sqrt(u)*anti(i)
    shift+=2*a*(B*residual(j,k)+D*residual(k,j))
    return (leading*u+(B*B+D*D)*offdiag(j,k,l)+shift).b

def grad(i,l):
    j,k=(i+1)%3,(i+2)%3
    a=c[i]*P.a[i]**(3-l)
    b=c[j]*P.b[j]**(3-l)
    d=c[k]*P.b[k]**(3-l)
    B=b*alpha[k];D=d*alpha[j];T=B+D-a
    v,s=jump(j,k,l),jump(k,j,l)
    upper=T*T*bound(i)+abs(T)*(B+D)*offdiag(j,k,l)+a*(B*v+D*s)
    upper=min(upper.b,polar(i,l,a,B,D))
    dr=b*P.xnorm(j,4)*cubic(k,4)+d*P.xnorm(k,4)*cubic(j,4)
    return (sqrt(upper)+h*dr)**2
def price(verbose=True):
    drift=lag.drifts()
    u=R(0)
    for l in range(4):
        lin=h*sum(grad(i,l) for i in J)
        move=lag.center(l)
        quad=2*h*h*sum((c[i]*P.b[i]**(3-l))**2*single(i) for i in J)
        u=sqrt((u+drift[l])**2+lin+move+quad)
        if verbose:print('lag, linear, displacement, quadratic, drift',l,*[float(x.b) for x in (lin,move,quad,drift[l])])
    total=(u*u/4).b
    if verbose:print('passive second',total)
    return total
if __name__=='__main__':
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        print('leg, residual, old lag4, new lag4',i,*[float(v.b) for v in (residual(i),P.offdiag(j,k,4),offdiag(j,k,4))])
    price()
