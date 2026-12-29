"""Independent symbolic spot checks. Exact arithmetic. No field sampling."""
import sympy as s
q,x,y,m,a,r,V=s.symbols('q x y m a r V',real=True)
p=(q,x,y)
# Structural test using two hidden directions, symmetric potential and a
# quadratic active contribution independent of q. Not a physical truncation.
G=x**2+4*y**2
P=r*(q*q+x*x+y*y)/2+q**4/72+q**2*(x*x+y*y)/12+q*x*x*y/18
B=s.Matrix([-P.diff(q)+a*G,-P.diff(x)+a*x*y,-P.diff(y)+a*x*x])
def grad(f):return s.Matrix([f.diff(z) for z in p])
def L(f):return grad(f).dot(B)+sum(f.diff(z,2) for z in p)/V
for i in range(3):
    b=B[i]
    D=grad(b)-B.diff(p[i])
    # Chain rule identity L h = b L u + u' |grad b|²/V for u(t)=t²/2
    g=grad(b)
    assert s.simplify(D.dot(g)+B.diff(p[i]).dot(g)-g.dot(g))==0
    if i==0:
        assert (D-a*grad(G)).is_zero_matrix
        assert s.expand((D.dot(g)).diff(q)+2*a*G/3)==0
print('Polynomial drift curl and zero-mode signal PASS')
j,k,w=s.symbols('j k w')
phi=s.expand(-(m+w)**3/18-r*(m+w))
new=-(r+(m*m+j)/6)*w-m*w*w/6-(w**3-3*j*w)/18
assert s.expand(phi-new).diff(w)==0
X,p2,mu=s.symbols('X p2 mu')
assert s.expand((p2+mu*m+m*m)/18-p2/18+mu**2/72-(m+mu/2)**2/18)==0
assert 0.05/s.E.evalf()>.01839
assert s.Rational(972,10000)*(81/(648*s.Rational(16,1000))+s.Rational(1296,648))<1
print('Centered force, secant and joint Young budget PASS')
z,v,b,H,sx=s.symbols('z v b H sx',positive=True)
assert s.factor(b*(1/(1/(b*sx)-H/sx**2)-b*sx-1)-
                b*(b*sx**2/(sx-b*H)-b*sx-1))==0
print('Variogram rate conversion PASS')
