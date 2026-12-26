"""Independent exact polynomial one-hidden-coordinate algebra check."""
import sympy as s
y,h=s.symbols('y h')
def E(f):
 p=s.Poly(s.expand(f),h)
 return s.expand(sum(c*(s.factorial2(n-1) if n else 1)for (n,),c in p.terms()if n%2==0))
Vvis=y**2/s.Integer(7);Vh=h*y/s.Integer(6)+(h*h-1)*y*y/s.Integer(9)
G_y=s.diff(Vvis+Vh,y);G_h=s.diff(Vh,h)
U=h*y/s.Integer(8)+h/s.Integer(11);D=G_y+U
for m in (2,4):
 p=sum(Vh**j/s.factorial(j)for j in range(m+1));Z=E(p);T=E(Vh**(m+1))/s.factorial(m+1)
 d=s.cancel(E(p*D)/Z)
 psi=Vvis+s.log(Z)+T/Z
 rhs=E(p*U)/Z+T*s.diff(Z,y)/Z**2
 assert s.cancel(d-s.diff(psi,y)-rhs)==0
 # negative Gaussian divergence inverse via Hermite expansion of centered p*(D-d).
 # Verify using only rational polynomials after multiplying d's denominator Z.
 F=s.expand(p*(Z*D-E(p*D)));assert E(F)==0
 N=0
 while F!=0:
  H=s.Poly(F,h);r=H.degree();assert r>0
  v=H.LC()*h**(r-1);N+=v
  F=s.expand(F-h*v+s.diff(v,h))
 assert s.expand(h*N-s.diff(N,h) - p*(Z*D-E(p*D)))==0
 assert s.cancel((h*N-s.diff(N,h))/Z/p-(D-d))==0
 print('m',m,'exact reference gradient gauge + hidden Stein inverse passed')
