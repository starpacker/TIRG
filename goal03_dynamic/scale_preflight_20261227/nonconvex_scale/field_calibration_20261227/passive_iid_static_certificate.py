"""Prospective nonasymptotic 95% two-moment interval at frozen R3 passive mass.
Ideal independent Gaussian/uniform law and exact rejection envelope assumed.
Empirical averages on stored IEEE samples are exact rationals; sampler arithmetic remains separate.
"""
import json
from math import factorial,isqrt,sqrt,pi
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from field_static_preflight import modes
N=65536; R=3; r=F('1.3109702761792865');m=F(2);seed=202612270821;Q=10**24
def lower_exp(x,n=40):return sum(x**j/F(factorial(j))for j in range(n+1))
def upper_exp(x,n=40):
    assert x>=0 and x<n+2
    return lower_exp(x,n)+(x**(n+1)/F(factorial(n+1)))/(1-x/F(n+2))
def up_sqrt(x):return F(isqrt(x.numerator*Q*Q//x.denominator)+1,Q)
def down_sqrt(x):return F(isqrt(x.numerator*Q*Q//x.denominator),Q)
def constants():
    _,K=modes(R);V=sum(F(1,int(k)+2)for k in K);D=(m-r)*V/2-V*V/8;envelope=F(3,2)*(m-r)**2
    assert upper_exp(envelope-D)<3
    logt=F('4.383');assert lower_exp(logt)>80
    d=int(np.count_nonzero(K==9));assert d==6
    C=F(3);caps=[F(20),F(4,5)];v=[C*3/m**2,C*(1+F(2,d))/(9+m)**2]
    ts=[m/4,F(d)*(9+m)/4];mgf=[F('1.415'),F(8)]
    tails=[C*a/(t*lower_exp(t*b))for a,t,b in zip(mgf,ts,caps)]
    rad=[up_sqrt(2*x*logt/N)+2*b*logt/(3*N)for x,b in zip(v,caps)]
    return dict(caps=caps,variance_upper=v,tail_upper=tails,bernstein_radius=rad,density_ratio_upper=C,jensen_log_weight=D,log_envelope=envelope)
def exact_square(z):return F(float(z.real))**2+F(float(z.imag))**2
def run(path):
    path=Path(path);meta=json.loads(path.with_suffix('.json').read_text());assert meta['R']==R and F(str(meta['r']))==r and meta['m']==float(m) and meta['seed']==seed and meta['n']==N and meta['complete']
    X=np.load(path)['X'];keys,K=modes(R);i0=np.flatnonzero(K==0)[0];shell=np.flatnonzero(K==9);assert len(X)==N
    P=constants();B=P['caps'];s0=F(0);s1=F(0)
    for row in X:
        s0+=min(B[0],exact_square(row[i0]))
        s1+=min(B[1],sum(map(exact_square,row[shell]))/len(shell))
    M=[s0/N,s1/N];lo=[max(F(0),x-y)for x,y in zip(M,P['bernstein_radius'])];hi=[x+y+z for x,y,z in zip(M,P['bernstein_radius'],P['tail_upper'])]
    assert lo[1]>0;ratio=[lo[0]/hi[1],hi[0]/lo[1]]
    pilo=F('3.1415926535897932384626');pihi=F('3.1415926535897932384627')
    xi=[down_sqrt(max(F(0),ratio[0]-1))/(2*pihi),up_sqrt(max(F(0),ratio[1]-1))/(2*pilo)]
    out=dict(scope='95% simultaneous nonasymptotic ideal-law iid clipped Bernstein interval; exact empirical stored-float moments; numerical rejection/Gaussian arithmetic not independently enclosed',
             R=R,r=str(r),m=str(m),seed=seed,n=N,constants={k:[str(v)for v in z]if isinstance(z,list) else str(z)for k,z in P.items()},
             clipped_mean=[str(v)for v in M],moment_intervals=[[str(a),str(b)]for a,b in zip(lo,hi)],xi_interval=[str(v)for v in xi],xi_display=list(map(float,xi)),ideal_iid_static_equivalence_pass=bool(F('.255')<=xi[0] and xi[1]<=F('.305')))
    path.with_name(path.stem+'_conditional_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:run(sys.argv[1])
    else:print({k:[float(v)for v in z]if isinstance(z,list)else float(z)for k,z in constants().items()})
