"""Reprice same archived conditional tail; no new physical or probability event."""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import argparse,hashlib,json
iv.dps=48
R=iv.mpf
def rat(x):return R(x.numerator)/R(x.denominator)
def up(x):
 z=F(int((x*10**16).b)+1,10**16);assert rat(z)>x;return z
def main(path):
 sha=hashlib.sha256(path.read_bytes()).hexdigest()
 assert sha=='f9a46a4c0e69cbb96d2444979af1bd48eb7701808c477178f12a655434500d64'
 d=json.loads(path.read_text());strike={int(k):F(v['call']) for k,v in d.items()}
 c=520;knots=sorted(k for k in strike if k>=c);assert knots[0]==c and knots[-1]==4000
 cost=R(0)
 for i,j in zip(knots,knots[1:]):
  x,y=iv.exp(R(i)/100),iv.exp(R(j)/100)
  delta=R(j-i)/100;slope=rat(strike[j]-strike[i])/(y-x)
  cost+=(rat(strike[i])-x*slope)*(delta+1/x-1/y)+slope*(delta+y-x)
 cost+=rat(strike[4000])*(82+iv.exp(R(-40)))+R('1.8e-16')
 T=up(cost)
 const=F('2.92')*(F('.000616031760613')+F('.000006159986725'))+F('.56')*F('.00007526458')+T
 old=F('.005035904106687');kap=F('.000683096980563183');coef=F('4.44')
 upper=up(rat(const+coef*kap));assert upper<old
 gain=old-upper
 width=iv.log(rat(F('.001866890641100')/F('.0000000203103100518')))+2*iv.log(rat(upper/F('.00003042971703683469')))
 rows={'scope':'original discrete MH only, inherited simultaneous condition and tail protection; not Gate D','source_sha256':sha,'B_fixed_upper':float(upper),'old_B_fixed_upper':float(old),'reduction_nat':float(gain),'A_unchanged_upper':.001866890641100,'log_contrast_width_upper':float(up(width)),'fixed_sign_tail_upper':float(T),'constant_upper':float(up(rat(const))),'kappa_coefficient':4.44,'sign_marginal_credit_coefficient':1.94,'no_new_risk':True}
 print(json.dumps(rows,indent=2));return rows
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('tails',type=Path);p.add_argument('--out',type=Path);a=p.parse_args();r=main(a.tails)
 if a.out:a.out.write_text(json.dumps(r,indent=2)+'\n')
