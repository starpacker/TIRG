"""Exact checks of the angular subterm. No trajectories and no fitted coefficients."""
import sympy as sp

def zero(expr):
    assert sp.expand(expr) == 0, sp.factor(expr)

def realvec(a,b):
    return sp.Matrix([a,b])

def cmplx(x,y):
    return x+sp.I*y

b1,b2,c1,c2,d1,d2,e1,e2,z=sp.symbols('b1 b2 c1 c2 d1 d2 e1 e2 z',real=True)
b,c,d,e=[cmplx(x,y) for x,y in ((b1,b2),(c1,c2),(d1,d2),(e1,e2))]
T_d=sp.Matrix([[d1,d2],[d2,-d1]])
T_e=sp.Matrix([[e1,e2],[-e2,e1]])
T=T_d+T_e
x_b=sp.sqrt(2)*realvec(b1,b2)
x_c=sp.sqrt(2)*realvec(c1,c2)
y_b=T*x_c
y_c=T.T*x_b
B=x_b.dot(x_b)/2
C=x_c.dot(x_c)/2
G=y_b.dot(y_b)+y_c.dot(y_c)
W=B+C
D=B-C
Zd=b*c*sp.conjugate(d)
Ze=b*e*sp.conjugate(c)
Z=sp.re(Zd+Ze).expand(complex=True)
Id=sp.im(Zd).expand(complex=True)
Ie=sp.im(Ze).expand(complex=True)
zero(x_b.dot(y_b)+x_c.dot(y_c)-4*Z)
T0=W*G+D*(y_b.dot(y_b)-y_c.dot(y_c))
zero(T0-8*(Z**2+Id**2+Ie**2))
zero((W+4*z*Z+z**2*G)*G+D*(y_b.dot(y_b)-y_c.dot(y_c))
     -(z*G+2*Z)**2-4*Z**2-8*(Id**2+Ie**2))
print('PASS two phases, T0 and Tz for arbitrary complex amplitudes')

R=sp.Rational
A=26/(3*sp.sqrt(2))
B0=R(28,3)
zero(A-2*117/(27*sp.sqrt(2)))
zero(B0-2*R(126,27))
delta,v,w=sp.symbols('delta v w',real=True)
k=B0*delta*v-R(5,24)*(1-delta)
zero((k+A**2*delta**2).subs({delta:R(1,16),v:R(1,12)}))
zero((w**2/4-A*delta*w-k)-(w/2-A*delta)**2+k+A**2*delta**2)
assert A/16 < R(2,5)
assert R(1,576) < R(1,100)
zero(sp.diff(w**2*(k+A*delta*w-w**2/4),w)-w*(2*k+3*A*delta*w-w**2))
u,V=sp.symbols('u V',real=True)
zero((R(2,3)*8*u**2+R(3,4)*V**2-4*u*V)-R(3,4)*(V-R(8,3)*u)**2)
zero(2*v**2-w**2*(v-w**2/8)-(w**2-4*v)**2/8)
print('PASS visible good region, quartic envelope, denominator constants')

p,q,s,t=sp.symbols('p q s t',real=True)
zero((s*p+t*q)*(p+q)-(s+t)*p*q-s*p*p-t*q*q)
zero((p**2+q**2)/4-p*q/2-(p-q)**2/4)
zero(v**2/4+8*w**2/729-2*sp.sqrt(2)*v*w/27-(v/2-2*sp.sqrt(2)*w/27)**2)
print('PASS localized mixed-moment remainder coefficients')

# Reproduce the measurement correction with symbolic conditional Gaussian moments.
nu=sp.symbols('nu0:3', real=True)
X=sp.symbols('X0:3')
Y=sp.symbols('Y0:3') # formal conjugates of X
def image(i,m,n):
    return sum(sp.binomial(m,j)*sp.binomial(n,j)*sp.factorial(j)*nu[i]**j*
               X[i]**(m-j)*Y[i]**(n-j) for j in range(min(m,n)+1))
for m in range(5):
    for n in range(5):
        zero(sum(sp.binomial(m,j)*sp.binomial(n,j)*sp.factorial(j)*(-nu[0])**j*
                 image(0,m-j,n-j) for j in range(min(m,n)+1))-X[0]**m*Y[0]**n)
Eprod=sp.prod(image(i,1,1)-nu[i] for i in range(3))
Estar=(image(0,2,0)*image(1,2,0)*image(2,0,2)
       +image(0,0,2)*image(1,0,2)*image(2,2,0))/2
If=(X[0]*X[1]*Y[2]-Y[0]*Y[1]*X[2])/(2*sp.I)
zero((Eprod-Estar)/2-If**2)
print('PASS exact complex Gaussian readout corrections and B imaginary square')
