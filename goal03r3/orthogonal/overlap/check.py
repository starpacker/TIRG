"""Independent exact checks. These finite models carry no physical prices."""
from fractions import Fraction as F
from itertools import product
import sympy as s

def passive():
    from math import comb
    # Symmetric binomial with both refreshes and reflections; odd eigenvalue -1/3.
    X=list(range(-3,4))
    pi={i:F(comb(6,i+3),64) for i in X}
    P={i:{j:pi[j]/3+F(i==-j,2)+F(i==j,6) for j in X} for i in X}
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i in X for j in X)
    pair={i:pi[i]*pi[i+1]/(pi[i]+pi[i+1]) for i in X[:-1]}
    assert all(pair.get(i,0)+pair.get(i-1,0)<=pi[i] for i in X)
    rho={i:sum(2*P[i][j]*P[i+1][j]/(P[i][j]+P[i+1][j]) for j in X) for i in X[:-1]}
    def dot(v,w):return sum(pi[i]*v[i]*w[i] for i in X)
    def step(v):return {i:sum(P[i][j]*v[j] for j in X) for i in X}
    def ordinary(v):return {i:(pi[i]*v[i]+pi.get(1-i,0)*v.get(1-i,0))/(pi[i]+pi.get(1-i,0)) for i in X}
    def proj(v):return {i:pi.get(1-i,0)*(v[i]+v.get(1-i,0))/(pi[i]+pi.get(1-i,0)) for i in X}
    for l,r in product(range(-4,5),repeat=2):
        y=dict(zip(X,map(F,[0,-l,-r,0,r,l,0])))
        # Zero boundary suppresses the unpaired atom at -3.
        z=proj(y)
        assert dot(z,z)==sum(pair[i]*(y[i]-y[i+1])**2/2 for i in X[:-1])
        assert dot(y,z)==dot(z,z) and proj(z)==z
        if l==0 and r==1:
            old=ordinary(y)
            assert dot(old,old)!=dot(z,z)
            print('plain versus mass-reflected costs',dot(old,old),dot(z,z))
        t=step(y)
        var={i:sum(P[i][j]*y[j]**2 for j in X)-t[i]**2 for i in X}
        for i in X[:-1]:
            assert rho[i]*(t[i]-t[i+1])**2<=2*(1-rho[i])*(var[i]+var[i+1])
        for m in range(6):
            eps=sum(pi[i] for i in X if abs(i)>m)
            h=min([rho[i] for i in X[:-1] if max(abs(i),abs(i+1))<=m]+[F(9,10)])
            assert dot(z,z)<=(dot(y,y)-dot(t,t))/h+2*max(map(abs,y.values()))**2*eps/(1-h)
    print('adjacent harmonic, projection, marginal exception',81*6,'exact tests')

def matrices():
    c,p,e,o,b,w,z=s.symbols('c p e o b w z',positive=True)
    def M(t):return s.Matrix([[t,0,0],[0,t,1],[0,1,p]])
    D=s.Matrix([[e,o,0],[o,e,0],[0,0,1]])
    T=D*M(c)*D.T
    avg=sum((T.subs({o:i*o,e:1+j*e}) for i,j in product((-1,1),repeat=2)),s.zeros(3))/4
    assert s.simplify(avg-M(c*(1+e**2+o**2)))==s.zeros(3)
    v=s.Matrix([e,o,w])
    L=(v.T*M(c).inv()*v)[0]
    assert not s.factor(L-(e**2+o**2)/c-(w-o/c)**2/(p-1/c))
    assert not s.factor(L-e**2/c-(o-w/p)**2/(c-1/p)-w**2/p)
    t=c*L+b*c**2*w**2/(1-b*(p*c-1))-e**2-(1+b)*o**2
    assert not s.factor(t-(o*(1-b*(p*c-1))-c*w)**2/((p*c-1)*(1-b*(p*c-1))))
    print('paired matrix, both energy charts, parity tilt: exact')
def obstruction():
    # Uniform pair with a translated-odd residual.
    z=F(1,10)
    assert (z-z)**2==0
    assert max(2*t*z-t*t for t in (F(0),z))==z*z
    print('two-point projected and unrestricted penalties',0,z*z)
if __name__=='__main__':
    assert __debug__
    passive()
    matrices()
    obstruction()
