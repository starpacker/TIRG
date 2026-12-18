"""Unweighted passive drift and the conditional rejection share of a squared offset."""
from mass import J,R,iv,sqrt,h,q,c,P,cubic,alpha,lru_cache,mu,prod,gate
from passive import C
from reversible_edge import drifts

def jump(j,k,l):
    if not l:return R(0)
    rev=sqrt(C.single_power(j)+sqrt(2*l*P.dirf(j)))
    t=sqrt(h*l/2)
    u=t*(sqrt(C.single_power(j))+rev)+h*P.xnorm(j,4)*cubic(k,4)
    return min(C.jump(j,k,l)[0].b,((2*u/(1+alpha[k]))**2).b)

def first(i,l):
    if not l:return R(0)
    j,k=i-1,(i+1)%3
    t=sqrt(h*l/2)
    a=sqrt(P.pair2(j,k))
    b=sqrt(2/R(q[j]*q[k]))
    return 2*(t*(a+mu(4)*b)+h*cubic(i,4)*b)/(1+alpha[i])
def delta(i,l,r):
    return 2*(sqrt(2*h*l)*mu(r)+h*cubic(i,r))/(1+alpha[i]) if l else R(0)
def second(i,l):
    if not l:return R(0)
    j,k=(i+1)%3,(i+2)%3
    simple=P.xnorm(i,6)*delta(j,l,6)*delta(k,l,6)
    t=sqrt(h*l/2)
    wide=t*t*(sqrt(C.single_power(i))+3*sqrt(R(2))*P.xnorm(i,4))
    wide+=2*t*h*P.xnorm(i,6)*mu(6)*(cubic(j,6)+cubic(k,6))
    wide+=h*h*P.xnorm(i,6)*cubic(j,6)*cubic(k,6)
    return min(simple.b,(4*wide/((1+alpha[j])*(1+alpha[k]))).b)

def center(l):
    r=3-l
    A=[c[i]*P.a[i]**r for i in J]
    B=[c[i]*P.b[i]**r for i in J]
    Q=[(1-v)/h for v in alpha]
    D=[B[i]*(1-alpha[i-1]*alpha[(i+1)%3])/h for i in J]
    u=abs(sum(A[i]*Q[i]-D[i] for i in J))*sqrt(R('.86388411')/prod(q))
    high=R(0)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        u+=abs(A[i]*Q[i]-D[j]-D[k])*first(i,l)+D[i]*second(i,l)
        u+=abs(B[j]*alpha[k]+B[k]*alpha[j]-A[i])*cubic(i,4)*sqrt(2/R(q[j]*q[k]))
        u+=B[j]*alpha[k]*cubic(i,6)*P.xnorm(j,6)*delta(k,l,6)
        u+=B[k]*alpha[j]*cubic(i,6)*P.xnorm(k,6)*delta(j,l,6)
        u+=h*B[i]*P.xnorm(i,6)*cubic(j,6)*cubic(k,6)
        high+=A[i]*P.xnorm(j,12)*P.xnorm(k,12)*P.gnorm(i,12)
        high+=B[i]*P.xnorm(i,12)*(P.xnorm(j,12)*P.gnorm(k,12)+P.xnorm(k,12)*P.gnorm(j,12)+h*P.gnorm(j,12)*P.gnorm(k,12))
    rows=[]
    for y,m,t in [(4.8,225,2.5),(5,235,2.4),(5.2,245,2.3),(5.4,250,2.2),(5.5,255,2.1),(5.6,265,2.2),(5.7,275,1.9),(5.8,285,1.7)]:
        p,eps=gate(str(y),m,str(t),False)
        # Choose the center offset using the global L2 cost and the
        # integrated upper bound for its square times rejection.
        V=min((u*u).b,(p*u*u+(1-p)*sqrt(eps)*high*high).b)
        rows.append((u*u*V/(u*u+V)).b)
    return h*h*min(rows)

def grad(i,l):
    j,k=(i+1)%3,(i+2)%3
    a=c[i]*P.a[i]**(3-l)
    b=c[j]*P.b[j]**(3-l)
    d=c[k]*P.b[k]**(3-l)
    B=b*alpha[k];D=d*alpha[j];T=B+D-a
    v,s=jump(j,k,l),jump(k,j,l)
    upper=T*T*P.pair2(j,k)+abs(T)*(B+D)*P.offdiag(j,k,l)+a*(B*v+D*s)
    dr=b*P.xnorm(j,4)*cubic(k,4)+d*P.xnorm(k,4)*cubic(j,4)
    return (sqrt(upper)+h*dr)**2
def price(verbose=True):
    drift=drifts()
    u=R(0)
    for l in range(4):
        lin=h*sum(grad(i,l) for i in J)
        move=center(l)
        quad=2*h*h*sum((c[i]*P.b[i]**(3-l))**2*C.single_power(i) for i in J)
        u=sqrt((u+drift[l])**2+lin+move+quad)
        if verbose:print('lag, linear, displacement, quadratic, drift',l,*[float(x.b) for x in (lin,move,quad,drift[l])])
    total=(u*u/4).b
    if verbose:print('passive second',total)
    return total
if __name__=='__main__':price()
