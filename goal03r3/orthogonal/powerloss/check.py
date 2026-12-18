"""Exact polynomial checks, with no data access and no random inputs."""
import sympy as s
from sympy import Matrix as Mat, Rational as R

def radial():
    # A single sine/cosine plane with the original normalization of the
    # quartic. F=r²/2 has density proportional to exp(-qF-F²/4).
    q,m,t=s.symbols('q mu F', positive=True)
    moment=[1,m]
    for k in range(1,10):
        moment.append(2*k*moment[k-1]-2*q*moment[k])
    def E(p):
        return s.expand(sum(c*moment[k] for (k,),c in s.Poly(p,t).terms()))
    def EF(p):return E(t*p)/m
    def zero(x):assert s.cancel(x)==0,x
    n=2
    a,b=q+3*t/2,q+t/2
    B=2*t
    G2=B*b*b
    j1=a+b
    j2=a*a+b*b
    j3=a**3+b**3
    D=t*b
    delta=G2-j1
    L2=B*(a*b-n)**2
    zero(E(D)-1)
    zero(E(t*D)-2*m)
    zero(E(D**2)-(6+E(B*a))/4)
    zero(EF(delta)-2/m)
    zero(EF(delta**2)-2*EF(j2)-n*(n+2)-4*E(j1)/m-6*n)
    zero(EF(B*delta)-2*(n+2)-4-2*E(B)/m)
    zero(EF(L2)-EF(j3+3*B)-E(j2+(3*a+b)*B)/m)
    print('weighted radial identities: all zero as polynomials in q, mu')

def midpoint():
    r,p,u,v,q,a=s.symbols('r p u v q a',real=True)
    x,z=Mat([r,p]),Mat([u,v])
    h=2*a*a
    def F(x):return x.dot(x)/2
    def V(x):return q*F(x)+F(x)**2/4
    def G(x):return (q+F(x)/2)*x
    J=G(x).jacobian(x)
    lo,hi=x-a*z,x+a*z
    d=hi-lo+h*G(lo)
    f=lo-hi+h*G(hi)
    w=-V(lo)-d.dot(d)/(4*h)
    wr=-V(hi)-f.dot(f)/(4*h)
    W=(wr+w)/2+V(x)+F(z)
    # The spatial fourth integral for a real plane is 3||x||^4/2.
    D=(z.dot(z)*x+2*x.dot(z)*z)/2
    Z3=3*z.dot(z)*z/2
    R=J*z+h*Z3/12
    U=x.dot(Z3)/3-(G(x)+h*D/4).dot(R)
    target=h*(z.dot(J*z)-G(x).dot(G(x)))/4+h*h*z.dot(Z3)/32
    target-=h*h*(R.dot(R)+G(x).dot(D))/8+h**3*D.dot(D)/64
    for p in [W-target,wr-w-2*a**3*U,(F(hi)-F(lo))**2-2*h*x.dot(z)**2]:
        assert s.cancel(p)==0
    print('midpoint log ratio, geometric log weight and squared jump: exact')

def hermite():
    x,y,z=s.symbols('x y z')
    def E(p):
        return sum(c*s.prod(s.factorial2(m-1) for m in k)
                   for k,c in s.Poly(p,x,y,z).terms() if not any(i%2 for i in k))
    a,b,c,l=map(R,['1/11','1/7','1/9','1/5'])
    f=a*(x**3-3*x)/6+x*(b*(y*y-1)+c*(z*z-1))/2
    u=l*x+f
    grad=lambda w:Mat([w.diff(t) for t in (x,y,z)])
    T=grad(f).jacobian([x,y,z])
    V=(T*T).applyfunc(E)
    assert V.is_diagonal()
    B=[a/2,b/2,c/2]
    coef=[(4*l*B[i]+V[i,i])/3 for i in range(3)]
    H2=sum(h*(t*t-1) for h,t in zip(coef,[x,y,z]))
    H=grad(l*x+f/3).dot(grad(u))
    H4=H-H2-E(u*u)
    assert E(H)==E(u*u)
    assert E(H2*H4)==E(H4)==0
    assert E(u**6)==5*E(H*u**4)
    assert E(H2**4)==3*E(H2**2)**2+48*sum(t**4 for t in coef)
    v2=s.trace(V*V)
    assert E(H4**4)<=(3+636*max(V.diagonal())**2/v2)*(v2/6)**2
    adj=E(f*f)+4*l*B[0]+4*sum(t*t for t in B)
    assert E((u*u-l*l*x*x)**2)==E(u**4)-3*l**4-2*l*l*adj
    print('Hermite orders, fourth contraction and zero-mode subtraction: exact')

if __name__=='__main__':
    assert __debug__
    midpoint()
    radial()
    hermite()
