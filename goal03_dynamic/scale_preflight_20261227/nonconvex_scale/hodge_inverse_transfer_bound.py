"""Pointwise weighted drift upper for transferring Gaussian inverse spectrum.
Outward scalar constants; gradient norms remain numerical, hence no physical PASS."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,re
from certify_passive_path_density import ex,sqrtup
from physical_quartic_batch_tangent import K,N
here=Path(__file__).resolve().parent
def bound(m):
    a=F(3,4);aa=m-1;v=sum(1/(F(int(k))+m)for k in K)
    # b=N^(1/4)/6, outward.
    b=sqrtup(sqrtup(F(N)))/6;Zlo=ex(aa*v/2-v*v/8)[0]
    # log derivative 1/s+2 b/(a+b*s)+aa/2-s/12 strictly decreasing.
    def d(s):return 1/s+2*b/(a+b*s)+aa/2-s/12
    lo=F(1,100);hi=F(100);assert d(lo)>0>d(hi)
    for _ in range(80):
        x=(lo+hi)/2
        if d(x)>0:lo=x
        else:hi=x
    # amplitude monotone; exponent maximum on interval attained clamp 6aa.
    x=max(lo,min(hi,6*aa));exhi=ex(aa*x/2-x*x/24)[1]
    C2=hi*(a+b*hi)**2*exhi/Zlo
    fac=ex(F(3,2)*aa*aa-aa*v/2+v*v/8)[1]
    return dict(mass=float(m),smax=[float(lo),float(hi)],density_ratio_upper=float(fac),weighted_C2_upper=float(C2),weighted_C_upper=float(sqrtup(C2)),sum_factor_upper=float(sqrtup(C2)+sqrtup(fac)))
def run19():
   z=json.loads((here/'hodge_scalar_top_exact.json').read_text());p=json.loads((here/'hodge_scalar_dual_fit_300.json').read_text())
   norms={1.75:(z['Hminus1']**2+p['lower_Hminus1']**2)**.5}
   for line in (here/'hodge_scalar_top_weight_transfer.log').read_text().splitlines():
      if line.startswith('transfer mass'):
         a=line.split();norms[float(a[2])]=float(a[-1])
   rows=[]
   for m,g in norms.items():
      b=bound(F(str(m)));b.update(gradient_Gaussian_numeric=g,fee_candidate=g*b['sum_factor_upper']);rows.append(b)
   out=dict(scope='strict pointwise scalar drift-density bound times numerical Gaussian inverse-gradient norm; negative transfer screen, not population error certificate',rows=rows)
   (here/'hodge_inverse_transfer_bound.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run19()
