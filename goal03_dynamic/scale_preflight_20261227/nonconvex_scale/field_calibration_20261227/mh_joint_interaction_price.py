"""Reprice same archived conditional tail receipt; no new events."""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import argparse,hashlib,json
iv.dps=48
R=iv.mpf
def rat(x):return R(x.numerator)/R(x.denominator)
def up(x):
    z=F(int((x*10**16).b)+1,10**16)
    assert rat(z)>x
    return z
def down(x):return -up(-x)
def main(path):
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    assert sha=='f9a46a4c0e69cbb96d2444979af1bd48eb7701808c477178f12a655434500d64'
    d=json.loads(path.read_text());strike={int(k):F(v['call']) for k,v in d.items()}
    c=430; knots=sorted(k for k in strike if k>=c);assert knots[0]==c and knots[-1]==4000
    cost=R(0)
    for i,j in zip(knots,knots[1:]):
        x,y=iv.exp(R(i)/100),iv.exp(R(j)/100)
        delta=R(j-i)/100;slope=rat(strike[j]-strike[i])/(y-x)
        cost+=(rat(strike[i])-x*slope)*(delta+1/x-1/y)+slope*(delta+y-x)
    cost+=rat(strike[4000])*(82+iv.exp(R(-40)))+R('1.8e-16')
    T=up(cost)
    base=F('2.935')*(F('.000616031760613')+F('.000006159986725'))+F('.00007526458')+T
    old=F('.005035904106687'); kap=F('.000683096980563183');coef=F('4.44')
    threshold=down(rat((old-base)/coef))
    gain_needed=up(rat(kap-threshold))
    rows={'scope':'new conditional threshold only; old endpoints unchanged until sign marginal lower bound certified','source_sha256':sha,'cutoff':c/100,'interaction_coefficient':float(coef),'mix_tail_coefficient':1,'fixed_sign_tail_upper':float(T),'constant_upper':float(up(rat(base))),'old_fixed_B_upper':float(old),'conditional_JS_threshold_lower':float(threshold),'old_drive_information_upper':float(kap),'sign_marginal_JS_needed_upper':float(gain_needed),'if_only_old_drive_information_upper':float(up(rat(base+coef*kap))),'no_new_risk':True}
    print(json.dumps(rows,indent=2));return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tails',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    r=main(a.tails)
    if a.out:a.out.write_text(json.dumps(r,indent=2)+'\n')
