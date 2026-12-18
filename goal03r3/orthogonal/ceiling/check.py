"""Small exact and soluble reference checks, unrelated to the archive."""
from mpmath import iv
import sympy as s
iv.dps=48
R=iv.mpf

def algebra():
    x=s.symbols('x',real=True)
    # Differentiate on the common positive branch.
    f=s.log(1+x)-3*s.log(1-x)+12*s.log(1-x/3)
    assert f.subs(x,0)==0
    assert not s.cancel(s.diff(f,x)-2*x*(1+5*x)/(3*(1-x*x)*(1-x/3)))
    z=s.symbols('z')
    d=1-z/2
    a=d+z*z/8
    b=-(d*d/4+a/12-d/3)
    c=d/24-s.Rational(1,36)
    p=(a+d*x*x/2+x**4/24)**2-(d*x+x**3/6)**2
    q=a*a+d*(a-d)*x*x-b*x**4+c*x**6+x**8/576
    assert not s.expand(p-q)
    y,w=s.symbols('y w')
    assert not s.expand(y**3-w*y**2+4*w**3/27-(y-2*w/3)**2*(y+w/3))
    print('reverse logarithm derivative, T4 and global minimum: exact')

def finite():
    # Nonsymmetric proposal; the accepted kernel has a negative eigenvalue.
    raw=s.Matrix([[1,20,3],[18,1,5],[5,4,1]])/58
    assert sum(raw)==1
    pi=[sum(raw[i,:]) for i in range(3)]
    P=s.zeros(3)
    st=s.Matrix([1,0,2])
    lost=four=tri=0
    for i in range(3):
        for j in range(3):
            p,q=raw[i,j],raw[j,i]
            P[i,j]=min(p,q)/pi[i]
            t=(st[i]-st[j])**2
            four+=p*t*t
            if p>q:
                lost+=(p-q)*t
                tri+=2*(p-q)**2/(p+q)
        P[i,i]+=1-sum(P[i,:])
    assert P.det()<0 and lost**2<=tri*four/2
    def dot(x,y):return sum(a*b*d for a,b,d in zip(x,y,pi))
    x=st-s.ones(3,1)*sum(a*p for a,p in zip(st,pi))
    def jump(k):return 2*(dot(x,x)-dot(x,P**k*x))
    for n in range(1,101):
        a=s.Rational(n,100)
        h=P*x-a*x
        cost=2*(1-a**16-16*a**15*(1-a))*dot(x,x)+16*a**15*jump(1)-240*dot(h,h)
        assert cost<=jump(16)
    print('rejection and ninety-nine interior spectral cuts plus endpoint: exact')

def gaussian():
    m=R('2.36')
    def moment(v):
        p=iv.exp(-m/v)
        return v*(1-p),2*v*v*(1-(1+m/v)*p)
    for a,b in [('.1','.10001'),('.1','.3'),('1','4')]:
        x=R(a)+R('.000747')
        y=R(b)+R('.000747')
        u,p=moment(x);v,q=moment(y)
        mu=v-u
        M=p+q-2*u*v
        z=mu/iv.sqrt(M)
        pair=z*iv.log((1+z)/(1-z))
        exact=(x-y)**2/(x*y)
        assert 0<2*z*z<pair<exact
        print('independent circular Gaussians: linear, two-point, true',*[float(r.b) for r in (2*z*z,pair,exact)])

if __name__=='__main__':
    algebra()
    finite()
    gaussian()
