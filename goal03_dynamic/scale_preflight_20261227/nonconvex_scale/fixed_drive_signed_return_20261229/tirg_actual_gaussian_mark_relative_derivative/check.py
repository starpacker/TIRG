# Independent synthetic algebra/stencil and Gaussian convolution sanity.
# No original model simulation.
import sympy as s
import numpy as np,json
from scipy.special import eval_hermitenorm
from scipy.integrate import quad
L=8;k=2
V=s.Matrix([[s.Rational(j)**n for j in range(L+1)]for n in range(L+1)])
rhs=s.Matrix([s.factorial(n)*int(n==k)for n in range(L+1)])
c=V.inv()*rhs
assert V*c==rhs
# latent law two neighboring points with opposite signs; true posterior small as sep tends zero
sep=.003
def normal(y):return np.exp(-y*y/2)/np.sqrt(2*np.pi)
def m(y):return .5*(normal(y-sep)+normal(y+sep))
def M(y):return .5*(normal(y-sep)-normal(y+sep))
p=np.sqrt(quad(lambda y:M(y)**2/m(y),-9,9,epsabs=1e-13)[0])
a=.15;q=3
shift=np.sqrt(quad(lambda y:M(y+a)**2/m(y),-9,9,epsabs=1e-12)[0])
bound=p**(1-1/q)*np.exp((q+1)*a*a/4)
assert shift<=bound
der=np.sqrt(quad(lambda y:(.5*(eval_hermitenorm(k,y-sep)*normal(y-sep)-eval_hermitenorm(k,y+sep)*normal(y+sep)))**2/m(y),-9,9,epsabs=1e-11)[0])
print(json.dumps({'scope':'exact stencil algebra and synthetic Gaussian toy numerical sanity only','stencil':list(map(str,c)),'p':p,'shift_norm':shift,'shift_bound':bound,'derivative_norm':der},indent=2))
