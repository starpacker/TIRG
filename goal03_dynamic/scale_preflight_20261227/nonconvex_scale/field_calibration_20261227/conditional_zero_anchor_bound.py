"""Actual R5 H+active-mean zero-mode anchor via conditional even passive virial
and exact Gaussian high-shell BL comparison. No physical acquisition."""
from tilted_density_reference import *
from collections import defaultdict,Counter
from itertools import product
from math import lcm
# binary actual g stored in existing coefficient ledger
g=F((P/'fn_field_R5_primal/A_MIX_ROOT0.txt').read_text().splitlines()[0])
W=[w for w in product(range(-5,6),repeat=3)if 0<sum(z*z for z in w)<=25]
KK=[9*sum(z*z for z in w)for w in W];assert len(KK)==514
def moments(a):
 s=[1/(F(k)+a)for k in KK];S=sum(s);D=lcm(*(z.denominator for z in s));v=[int(z*D)for z in s];conv2=defaultdict(int)
 for p,z in zip(W,v):
  for w,c in zip(W,v):conv2[(p[0]+w[0],p[1]+w[1],p[2]+w[2])]+=z*c
 v2=2*sum(z*z for z in s)
 v3=F(6*sum(c*conv2[w]for w,c in zip(W,v)),D**3)
 v4=F(24*sum(c*c for c in conv2.values()),D**4)
 weights=[F(k)*z for k,z in zip(KK,s)];sq=sum(z*z for z in weights);ec4=12*sq*sq+48*sum(z**4 for z in weights)
 return S,v2,v3,v4,ec4
def run(a,c,step):
 p=2;L=F(4);vals,lam,mass,A,U,G,stats=node_grid(p,a,c,step,L);n=int(L/step);eps=q(step*step/(4*mass));power=q(1/lam);s,v2,v3,v4,ec4=moments(a);d0=(a-r)*s/2-u*s*s/8;d2=-u*s/4;det=highdet(a,c)
 bins=[F(0),F(1,4),F(1,2),F(1),F(3,2),F(2),F(5,2),F(3),F(7,2),F(4)];out=[]
 for lo0,hi0 in zip(bins,bins[1:]):
  assert int(lo0/step)*step==lo0 and int(hi0/step)*step==hi0
  lb=+float('inf');ub=-float('inf');cvmax=0;zmax=0
  for j in range(int(lo0/step),int(hi0/step)):
   x=iv.mpf([q(j*step).a,q((j+1)*step).b]);x2=x**2
   h=min(iv.mpf(1),(iv.mpf(max(vals[j+n],vals[j+n+1]))+eps).b)
   expo=-q(2*d0)-q(2*d2+A)*x2+q(U)*x2*x2+q(G)+power*iv.ln(h)
   m2=(det*iv.exp(expo)).b
   if (q(min(KK)-a+2*r)+q(u/3)*x2).a>0:
    detalt=I(1)
    for k,mult in Counter(KK).items():detalt*=(q(F(k)+a)/(q(F(k)-a+2*r)+q(u/3)*x2))**(I(mult)/2)
    alt=iv.exp(-q(2*d0)-q(2*d2)*x2)*detalt
    m2=min(m2,alt.b)
   assert m2>=1,(j,m2)
   cv=iv.sqrt(m2-1);D2=iv.sqrt(m2)
   b0=q(r+u*s/2)+q(u/2)*x2
   mean=(q(r)+q(u/2)*x2)*q(s)+q(u*s*s/2)
   var=(b0**2)*q(v2)+(q(u/2)*x)**2*q(v3)+q(u/6)**2*q(v4)
   center=q(H)+q(g)*(I(len(W))-mean);rad=q(abs(g))*cv*iv.sqrt(var)
   lb=min(lb,lo(center-rad));ub=max(ub,hi(center+rad))
   cvmax=max(cvmax,hi(cv));zmax=max(zmax,hi(q(abs(g))*iv.sqrt(D2)*iv.sqrt(iv.sqrt(q(ec4)))))
  row=dict(abs_x_interval=[str(lo0),str(hi0)],conditional_CV_upper=cvmax,Psi_prime_interval=[lb,ub],conditional_centered_beta0_L2_upper=zmax);out.append(row);print(row,flush=True)
 j=dict(scope='R5 actual H+g conditional active zero mean via exact virial, no data; x-conditioned high Gaussian plus BL moment bound, even passive conditional law',a=str(a),c=str(c),H=str(H),g=str(g),step=str(step),high_S=str(s),bins=out,layers=stats)
 (P/f'R5_ZERO_ANCHOR_a{a}_c{c.numerator}-{c.denominator}_{step.denominator}.json').write_text(json.dumps(j,indent=2)+'\n')
if __name__=='__main__':run(F(sys.argv[1]),F(sys.argv[2]),F(sys.argv[3]))
