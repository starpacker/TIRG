"""A shared expansion of the antipodal and static powers under reversible P."""
from projected import *
cap=dirichlet.kappa
def q4(i):
    j,k=(i+1)%3,(i+2)%3
    return (4*dirichlet.bound(i)/R(q[j]*q[k]))**R('.25')
def skew(i):
    # <V,(P-b)V> minus h(r_jk+r_kj)-(1-a_j)(1-a_k)||V||^2.
    j,k=(i+1)%3,(i+2)%3
    u=dirichlet.bound(i)
    x,y=[P.gnorm(p,4) for p in (j,k)]
    # Joint one-sided moment of the even two-noise and odd one-noise terms.
    # A separate triangle bound would use q4(i) to power one.
    return (h*h*s(u)*x*y+s(cap)*h*s(u+h*(x*x+y*y)*q4(i)**2)).b
def anti(i):
    j,k=(i+1)%3,(i+2)%3
    main=Dx(j,k)+Dx(k,j)
    main+=(1-a[j])*(1-a[k])*s(dirichlet.bound(i))/h+h*P.gnorm(j,4)*P.gnorm(k,4)
    miss=4*cap+s(cap)*(2*h*(P.gnorm(j,4)**2+P.gnorm(k,4)**2)+h*h*P.gnorm(j,8)**2*P.gnorm(k,8)**2)
    return min(dirichlet.anti(i).b,(main+s(miss)).b)
@lru_cache(None)
def large(j,k):
    # ||(P-a_k) F_j X_k||
    i=3-j-k
    first=h*s(s(R(24)*pair.M[pair.I[j]]))/q[j]*R(n[k])**R('.25')*d4[k]
    t=s(2*dirichlet.bound(i)/q[j])
    # PF_j - F_j = 2(a_j-1)F_j + 2h Re X_j^* D^0_j + E alpha |delta_j|^2
    second=2*(1-a[j])*t+2*h*monomial(j,i,2)
    second+=2*h*s(dirichlet.single(k))+h*h*P.xnorm(k,4)*P.gnorm(j,8)**2
    # E alpha delta F_j delta X_k, use the complete Gaussian first.
    _,v,w=dirichlet.costs(j)
    third=h*s(v)*P.gnorm(k,4)+s(2*h*s(cap)*w+h*h*w*P.gnorm(k,4)**2)
    return (first+second+third).b
@lru_cache(None)
def diagonal(j):
    # Remove the linear F_j part before comparing different powers of P.
    t=(1-a[j])**2*s(dirichlet.single(j)/q[j])+2*h*Dx(j,j)
    rej=8*h*h*cap+s(cap)*(8*h**3*P.gnorm(j,4)**2+h**4*P.gnorm(j,8)**4)
    return (t+s(h**4*P.gnorm(j,4)**4+rej)).b
@lru_cache(None)
def covariance(j,k):
    x,y=pair.I[j],pair.I[k]
    scale=(q[j]+pair.beta/2)*(q[k]+pair.beta/2)
    return ((s(pair.residual(x)*pair.residual(y))+R('4.26')*s(dirichlet.bound(3-j-k))/2)/scale).b
@lru_cache(None)
def power(j,k,l):
    if l<2:return dirichlet.offdiag(j,k,l)
    x,y=a[j]**2,a[k]**2
    d=sum(x**r*y**(l-1-r) for r in range(l))
    upper=d*dirichlet.offdiag(j,k,1)+abs(x**l-1-d*(x-1))*covariance(j,k)
    upper+=l*(l-1)/2*diagonal(j)*diagonal(k)
    return min(dirichlet.offdiag(j,k,l).b,upper.b)
def signed(i,l,A,B,D):
    if not l:return ((A-B-D)**2*dirichlet.bound(i)).b
    j,k=(i+1)%3,(i+2)%3
    x,y,z=a[j],a[k],b[i]
    assert 0<x<1 and 0<y<1 and 0<z<1 and (x*y-z).a<=0<=(x*y-z).b
    u=dirichlet.bound(i)
    L=l*(l-1)//2
    R0=z**l-l*z**(l-1)*(1-x)*(1-y)
    lead=A*A+B*B+D*D+2*B*D*R0-2*A*(B*y**l+D*x**l)
    assert lead>0
    upper=lead*u+(B*B+D*D)*power(j,k,l)
    upper+=2*B*D*(l*z**(l-1)*skew(i)+L*h*h*anti(i)**2)
    for m,p,U,V in ((j,k,B,D),(k,j,D,B)):
        shift=abs(V*z**(l-1)-A*a[p]**(l-1))
        upper+=2*U*h*d2[p]*(l*shift*s(2*u/q[m])+A*L*large(m,p))
    return upper.b
def grad(i,l):
    j,k=(i+1)%3,(i+2)%3
    A=c[i]*a[i]**(3-l)
    B=c[j]*b[j]**(3-l)
    D=c[k]*b[k]**(3-l)
    v=signed(i,l,A,B*alpha[k],D*alpha[j])
    shift=B*P.xnorm(j,4)*mass.cubic(k,4)+D*P.xnorm(k,4)*mass.cubic(j,4)
    return min(dirichlet.grad(i,l).b,((s(v)+h*shift)**2).b)
if __name__=='__main__':
    assert __debug__
    for i in J:
        display('leg,skew,anti,large',i,skew(i),anti(i),large((i+1)%3,(i+2)%3))
        for l in range(4):display('l,old,new',l,dirichlet.grad(i,l),grad(i,l))
    price(True,grad)
    W.M.rebase.guard()
