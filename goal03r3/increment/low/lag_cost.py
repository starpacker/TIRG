"""Cross-shell passive Dirichlet costs and the repeated-index correction."""
from translation import *
from charge import dirf, value as variance

@lru_cache(None)
def energy(i,same):
    # q^4 times the passive Dirichlet energy of f_i f_i'.
    Q=R(q[i])
    root=sqrt(Q)
    e4=R(24 if same else 4)
    e6=R(720 if same else 48)
    e3=R(6 if same else 2)
    rx=R(24)**R('.25')
    x=2*sqrt(R(2))+2*sqrt(e4)+2*cubic(i,4)*e6**R('.25')/root+h*gnorm(i,8)**2*rx
    y=(1-h*Q)*sqrt(e3)+h*root*cubic(i,4)*rx
    return 2*((h*Q*x)**2+4*h*Q*y*y+8*(h*Q)**2)

@lru_cache(None)
def product_price(j,k,l):
    costs=R(0)
    for u,v,p in ((1,1,1/R(12)),(1,0,1/R(n[j])-1/R(12)),
                  (0,1,1/R(n[k])-1/R(12)),(0,0,1-1/R(n[j])-1/R(n[k])+1/R(12))):
        x=(1+u)*(1+v)+l*sqrt(energy(j,u)*energy(k,v))
        y=sqrt(R((4+20*u)*(4+20*v)))
        costs+=p*min(x.b,y.b)
    return sqrt(costs)/(q[j]*q[k])

@lru_cache(None)
def increment(i,r):
    # L^r norm of E[delta f_i^2 | x] for the passive ungated candidate
    y=xnorm(i,2*r)+h*gnorm(i,2*r)
    z=2+2*xnorm(i,4*r)*gnorm(i,4*r)+h*gnorm(i,4*r)**2
    return h*h*z*z+4*h*y*y+4*h*h

@lru_cache(None)
def direct(i):
    v=variance(i)
    xg=sqrt((2+2*q[i]*v+2*R('4.26')*sqrt(R(2))/q[i])/4)
    return h*(2*xg+h*gnorm(i,4)**2)

rej=R('.008767')

@lru_cache(None)
def residual(i):
    return direct(i)+min(sqrt(rej**(1-1/R(r))*increment(i,r)).b for r in (2,3,4,6))

@lru_cache(None)
def offdiag(j,k,l):
    if not l:return R(0)
    a=(direct(j)*direct(k)+sqrt(rej*increment(j,2)*increment(k,2)))/2
    b=residual(j)*residual(k)
    return min((l*a+l*(l-1)/2*b).b,(l*sqrt(dirf(j)*dirf(k))).b)

if __name__=='__main__':
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        print('i, repeated and distinct, relative cross prices',i,*[float(x.b) for x in (energy(i,1),energy(i,0),*[offdiag(j,k,l)/(l*sqrt(dirf(j)*dirf(k))) for l in range(1,5)])])
