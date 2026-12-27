"""Dimension-free sufficient quartic response error constants.
The response and tangent moment inputs are deliberately not assumed certified."""
from math import factorial
from pathlib import Path
import json
# path actual passive-to-reference L² density ratio <=98 from earlier exact Feynman--Kac proof
def B(r,p):
    # gaussian derivative Hermite energy and vector-valued hypercontractivity
    n=factorial(4)/factorial(4-r)
    if r==4:return n**.5
    return 98**(1/p)*n**.5*(2*p-1)**((4-r)/2)
def estimate(m):
    # m are actual physical Lp bounds; p=8 unless h error L2.
    # Actual whitened detector+path y, trial shifted camera y' with saved same detector.
    # normalized quartic phi unit L²(gamma_C), all multilinear norms HS.
    h0,eh=m['hbar8'],m['herror2'];va,vs,w=m['va8'],m['vs8'],m['w8']
    va1,vs1,w1=m['vabar8'],m['vsbar8'],m['wbar8'];da,ds,dw=m['vaerror8'],m['vserror8'],m['werror8'];dy=m['yerror8']
    # split h*Dphi*va, w*Dphi, and D²phi[vs,va] and Taylor in y'−y.
    # p>= factor count; use Holder (2,4,4) precisely for epsilon h term.
    e_h=eh*B(1,4)*va
    e_v=h0*B(1,8)*da
    e_w=B(1,8)*dw
    e_cross=B(2,8)*(ds*va+vs1*da)
    y1=sum(B(j+1,8)*dy**j/factorial(j)for j in range(1,4))
    y2=sum(B(j+2,8)*dy**j/factorial(j)for j in range(1,3))
    e_y=y1*(h0*va1+w1)+y2*vs1*va1
    return {k:2*v for k,v in dict(h=e_h,first_tangent=e_v,second_tangent=e_w,cross=e_cross,position=e_y,total=e_h+e_v+e_w+e_cross+e_y).items()}
if __name__=='__main__':
    r=dict(scope='rigorous dimension-independent sufficient constants conditional on certified physical tangent moments; no actual tangent bound assumed',derivative_constants={str(p):[B(r,p)for r in range(1,5)]for p in [2,4,8]},h_error_coefficient_for_unit_va8=2*.508*B(1,4),unit_second_tangent_error_fee=2*B(1,8))
    Path(__file__).with_suffix('.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
