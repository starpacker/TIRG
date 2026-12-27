"""Strict 1D conditional-Jensen normalization lower using the uniform Fourier mode.
True passive finite-cutoff Gibbs, same physical model.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
from certify_passive_path_density import ex,K
def sqrtlo(x,D=10**36):return F(isqrt(x.numerator*D*D//x.denominator),D)
def run(m=F(7,4),step=F(1,128),zmax=F(5)):
    v=sum(F(n,1)/(F(k)+m)for k,n in K.items());vy=v-1/m;a=m-1
    const=a*vy/2-vy*vy/8
    # exp in z includes standard Gaussian density: -(1/2+vy/4)*z²-z⁴/24.
    # Function decreases on z>=0, right endpoint Riemann sum is rigorous lower.
    n=int(zmax/step);sumlo=F(0);D=10**40
    for j in range(1,n+1):
       z=step*j;p=-(F(1,2)+vy/4)*z*z-z**4/24
       lo=ex(p)[0];sumlo+=F(lo.numerator*D//lo.denominator,D)
    # rational upper π: 3.141593 > π; use Machin alternating bounds for explicit check.
    def atan_bounds(x):
       s=sum((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(40));return s,s+x**81/81
    al,ah=atan_bounds(F(1,5));bl,bh=atan_bounds(F(1,239));pi_hi=16*ah-4*bl;assert pi_hi<F(3141593,10**6)
    zz=2*sqrtlo(m/(2*pi_hi))*ex(const)[0]*step*sumlo
    old=ex(a*v/2-v*v/8)[0];sup=ex(F(3,2)*a*a)[1]/zz
    out=dict(scope='strict conditional Jensen physical passive normalization lower, uniform mode integrated by right Riemann sum',m=str(m),step=str(step),zmax=str(zmax),ny=n,old_Z_lower=float(old),new_Z_lower=float(zz),new_Z_lower_rational=str(zz),density_sup_upper=float(sup),density_sup_upper_rational=str(sup),old_density_sup=float(ex(F(3,2)*a*a)[1]/old))
    (Path(__file__).resolve().parent/'passive_density_conditional_normalizer.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if not k.endswith('rational')},flush=True)
if __name__=='__main__':run()
