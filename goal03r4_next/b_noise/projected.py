"""Backward projection of the drift cross term. Original passive, four microsteps."""
from orbit import *
from noise import h,alpha,lag
from math import factorial
q=mass.q
a=P.a
b=P.b
c=mass.c
n=mass.n
Zmax=R('7.445252')
rate=R('1.273945')/R('1.2929168')
d2=[s(rate)*R(v) for v in ('.224360','.213677','.174759')]
d4=[s(s(rate))*R(v) for v in ('.442078','.437598','.431617')]
g2=[s(rate)*R(v) for v in ('.060006','.072495','.094867')]
g4=[s(s(rate))*R(v) for v in ('.549408','.549471','.549678')]
def geo(a,l):return sum(a**i for i in range(l))
@lru_cache(None)
def monomial(i,leg,m):
    # Product M² = q|X|² for m=1 or product of two charges complementary to leg for m=2.
    j,k=(leg+1)%3,(leg+2)%3
    norm=q[leg] if m==1 else q[j]*q[k]
    v,w=(g2[i],g4[i]) if m==1 else (d2[i],d4[i])
    vals=[]
    for m4 in range(10,101):
        L=R(m4)/4
        if m==1: tail=2*iv.exp(-L)
        else:
            x=2*s(L)
            # P_gamma(F_j F_k > t²/4) <= sqrt(pi*t/2)(1+3/(8t))e^-t
            # Multiply by the Jensen maximum ratio for two-mode Gibbs marginals.
            total=R('4.168')
            u=2/R(q[j])+2/R(q[k])
            pref=iv.exp(u*(total-u)/4+u*u/8)
            def M(t):return factorial(t)*sum(x**r/factorial(r) for r in range(t+1))
            tail=iv.exp(-x)*pref*s(iv.pi/2)*(1+3/(8*x))*((M(4)+x*M(3))/4-L*(M(2)+x*M(1)))/(2*s(x))
        vals.append((L*v**2+s(n[i]*tail)*w**2).b)
    return s(min(vals)/norm).b
@lru_cache(None)
def Dx(i,j):
    v,w=d2[i],d4[i]
    vals=[]
    for m in range(1,81):
        L=R(m)/8
        vals.append((L*v**2+s(2*n[i]*iv.exp(-L))*w**2).b)
    return s(min(vals)/q[j]).b
def cost(i):
    # L2 of D_i V_i, G_i U_i, valid at any lag by marginal Gibbs laws.
    return monomial(i,i,2),monomial(i,i,1)
def drift(l):
    return h*sum(c[i]*(a[i]**(3-l)*cost(i)[0]+b[i]**(3-l)*cost(i)[1]) for i in J)
def projection(l):
    # Conditional F_l given the later field. Reverse expansion uses j accepted or rejected steps.
    t=abs(sum(c[i]*(a[i]**(4-l)*b[i]**l-b[i]**(4-l)*a[i]**l) for i in J))
    T=s(R('.842324')/np_prod(q))
    r=0
    for i in J:
        x,y=cost(i)
        r+=h*c[i]*(a[i]**(4-l)*geo(b[i],l)*y+b[i]**(4-l)*geo(a[i],l)*x)
    return (t*T+r).b
def np_prod(t):return t[0]*t[1]*t[2]
@lru_cache(None)
def cross(i):
    # Single triangle product rms for two shell functions evaluated at arbitrary times.
    return s(n[i])*d4[i]*g4[i]
@lru_cache(None)
def one(i):
    # E |G^0_i(z)|² Var[U_i at next step | current].
    rej=min(((206*g2[i]**2+Zmax*g4[i]**2)/2).b,
            (s(n[i])*g4[i]**2*P.gnorm(i,4)**2).b)
    return (2*h*g2[i]**2+h*h*rej).b
@lru_cache(None)
def two(i):
    j,k=(i+1)%3,(i+2)%3
    # E |D^0_i(z)|² Var[V_i at next step | current].
    f2=d2[i]
    f4=d4[i]*R(n[i])**R('.25')
    linear=sum((Dx(i,p)+h*f4*P.gnorm(p,4))**2 for p in (j,k))
    shift=f4*(P.xnorm(j,8)*P.gnorm(k,8)+P.xnorm(k,8)*P.gnorm(j,8)+h*P.gnorm(j,8)*P.gnorm(k,8))
    return (2*h*linear+4*h*h*f2**2+h*h*shift**2).b
def residual(l):
    val=R(0)
    for i in J:
        U=V=R(0)
        for _ in range(l):
            U=s((a[i]*U+h*cross(i))**2+one(i))
            V=s((b[i]*V+h*cross(i))**2+two(i))
        val+=c[i]*(a[i]**(3-l)*V+b[i]**(3-l)*U)
    return (h*val).b
def pairing(v,d,f,r):
    if v==0:return R(0)
    v,d,f,r=map(lambda x:x.b,(v,d,f,r))
    simple=v*d
    if f*f*d*d+r*r*v*v<simple**2:
        return (f*s(d*d-r*r)+r*s(v*v-f*f)).b
    return simple.b
def price(show=True,grad=None):
    if grad is None:grad=dirichlet.grad
    u=R(0)
    for l in range(4):
        d=drift(l)
        f=projection(l)
        r=residual(l)
        linear=h*sum(grad(i,l) for i in J)
        move=lag.center(l)
        quad=2*h*h*sum((c[i]*b[i]**(3-l))**2*dirichlet.single(i) for i in J)
        before=u
        pair=pairing(u,d,f,r)
        u=s(u**2+d**2+2*pair+linear+move+quad)
        if show:display('lag,u,d,f,r,pair,old,linear,move,quad',l,before,d,f,r,pair,before*lag.drifts()[l],linear,move,quad)
    total=u*u/4
    if show:display('passive second',total)
    return total.b
if __name__=='__main__':
    assert __debug__
    for i in J:display('leg',i,*cost(i),one(i),two(i))
    price()
    W.M.rebase.guard()
