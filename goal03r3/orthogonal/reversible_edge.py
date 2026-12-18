"""Four-step reversible variance in the original antisymmetric camera B score."""
from accepted import *
import passive as M
from passive import C
@lru_cache(None)
def drifts():
    # L2 for each true passive predictive residual, before multiplying by h.
    d2=list(map(R,('.224360','.213677','.174759')))
    d4=list(map(R,('.442078','.437598','.431617')))
    g2=list(map(R,('.060006','.072495','.094867')))
    g4=list(map(R,('.549408','.549471','.549678')))
    import secondary as X
    def bound(i,m,a,b):
        # Normalize with Q and use the maximum over the orbital triangles.
        res=12
        L=([14,13,13] if m==1 else [10,10,12])[i]
        p=R(0)
        for tick in range(48*res):
            u=R(tick)/res
            v=u+1/R(res)
            upper=X.marginal(i,m,tick,res)
            loss=max(R(0),((v/m)**m-L).b)**2-max(R(0),((u/m)**m-L).a)**2
            p+=upper*loss
        p+=R('1e-9')
        return sqrt(L*a*a+sqrt(p)*b*b)
    x=[bound(i,2,d2[i],d4[i])/sqrt(R(q[i-1]*q[(i+1)%3])) for i in J]
    y=[bound(i,1,g2[i],g4[i])/sqrt(R(q[i])) for i in J]
    return [h*sum(c[i]*(P.a[i]**(3-l)*x[i]+P.b[i]**(3-l)*y[i]) for i in J) for l in range(4)]

def displacement(l):
    r=3-l
    A=[c[i]*P.a[i]**r for i in J]
    B=[c[i]*P.b[i]**r for i in J]
    Q=[(1-v)/h for v in alpha]
    G=[B[i]*(1-alpha[i-1]*alpha[(i+1)%3])/h for i in J]
    p=abs(sum(A[i]*Q[i]-G[i] for i in J))*sqrt(R('.86388411')/prod(q))
    v=w=f=g=u=R(0)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        v+=abs(A[i]*Q[i]-G[j]-G[k])*P.jump_pair(i,l)
        w+=G[i]*P.pair_jump(i,l)
        f+=abs(B[j]*alpha[k]+B[k]*alpha[j]-A[i])*cubic(i,4)*sqrt(2/R(q[j]*q[k]))
        def diff(j,k):
            return cubic(i,6)*P.xnorm(j,6)*(sqrt(2*h*l)*mu(6)+h*P.gnorm(k,6)) if l else R(0)
        g+=B[j]*alpha[k]*diff(j,k)+B[k]*alpha[j]*diff(k,j)
        u+=h*B[i]*P.xnorm(i,6)*cubic(j,6)*cubic(k,6)
    return sum((p,v,w,f,g,u))
def grad(i,l):
    j,k=(i+1)%3,(i+2)%3
    a=c[i]*P.a[i]**(3-l)
    b=c[j]*P.b[j]**(3-l)
    d=c[k]*P.b[k]**(3-l)
    B=b*alpha[k];D=d*alpha[j]
    T=B+D-a
    v=C.jump(j,k,l)[0]
    s=C.jump(k,j,l)[0]
    upper=T*T*P.pair2(j,k)+abs(T)*(B+D)*P.offdiag(j,k,l)+a*(B*v+D*s)
    dr=b*P.xnorm(j,4)*cubic(k,4)+d*P.xnorm(k,4)*cubic(j,4)
    return (sqrt(upper)+h*dr)**2
def price(verbose=True):
    drift=drifts()
    v=[]
    for l in range(4):
        lin=h*sum(grad(i,l) for i in J)
        move=h*h/2*displacement(l)**2
        quad=2*h*h*sum((c[i]*P.b[i]**(3-l))**2*C.single_power(i) for i in J)
        v.append(lin+move+quad)
        if verbose:print('l, linear, displacement, quadratic, drift',l,*[float(x.b) for x in (lin,move,quad,drift[l])])
    es=((sqrt(v[2])+drift[3])**2+v[3])/2
    u=R(0)
    for x,y in zip(v,drift):
        u=sqrt((u+y)**2+x)
    direct=u*u/4
    if verbose:print('Efron-Stein, direct',*[float(x.b) for x in (es,direct)])
    return min(es.b,direct.b)
if __name__=='__main__':price()
