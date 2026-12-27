"""Interval reprice of original R3 local direction-log-ratio Hessian tail.
No new sampling; conditional on old H(.55)->true full path TV certificate."""
from mpmath import iv
from fractions import Fraction
import math,json
from pathlib import Path
iv.dps=60
R=iv.mpf
h=R('.001');g=R('.02');k=45;nu=R('.000224')
tv=R('.000000006421563');Z=R('.62632568');N=123
def upper(x,scale=10**24):
    f=Fraction(int((x*scale).b)+1,scale)
    assert R(f.numerator)/f.denominator > x
    return f
def norm_R(p):
    r=R('1.8')+iv.sqrt(R('3.24')+12*p)
    return r*(iv.exp(R('.3')*r-r*r/24)/Z)**(R(1)/p)
def norm_G(p):
    return iv.sqrt((2*p-1)*(1+norm_R(p)/2))
def norm_f(p):
    return g*R(math.prod(N+2*j for j in range(2*p)))**(R(1)/(2*p))
def norm_gauss(p):
    return R(math.prod(range(1,p,2)))**(R(1)/p)
def norm_c(p):
    drift=iv.exp(R('.55')/p)*(norm_G(p)+norm_f(p))
    increment=iv.sqrt(2*h)*norm_gauss(p)+h*drift
    return 2*nu*g*k*increment
def main():
    rows=[]
    for c0 in ('0.00005','0.000075','0.0001','0.000125','0.00015','0.0002','0.00025','0.0005'):
        options=[(upper(3*(norm_c(p)/R(c0))**p+tv),p)for p in range(2,66,2)]
        cost,p=min(options)
        row={'threshold_white_hessian':float(c0),'tail_all_three_original_upper':float(cost),'selected_p':p,'cap_Lp_upper':float(upper(norm_c(p)))}
        rows.append(row)
    print(json.dumps(rows,indent=2))
    return rows
if __name__=='__main__':
    rows=main();(Path(__file__).parent/'MH_LOCAL_CURVATURE_TAIL.json').write_text(json.dumps({'scope':'three interior accepted frame blocks, original fixed drive path tail conditional on old TV event; no full covariance or KL endpoint claim','rows':rows},indent=2)+'\n')
