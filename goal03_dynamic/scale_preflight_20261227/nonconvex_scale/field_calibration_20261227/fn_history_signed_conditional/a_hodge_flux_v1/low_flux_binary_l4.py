"""Exact binary Gaussian low r_b unweighted L4 momentum-block upper."""
from pathlib import Path
import sys,json,hashlib,math
from fractions import Fraction as F
OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent.parent))
from passive_conditional_bbar_charge_l4 import charge4,normal_moment,scalar4,ivf,up,keys,iv
from passive_conditional_bbar_control import FieldStrang,PARAM,H
OUT=Path(__file__).resolve().parent;BASE=OUT.parent.parent;M=FieldStrang(5,PARAM[5][0],0,H).model
R=5;m=F(float(M.m[0]));r=F(float(M.rs[0]));u=F(float(M.u));g=F(float(M.g))
def main():
 source=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];W=keys(R);K=[9*sum(x*x for x in k)for k in W];s=tuple(1/(F(k)+m)for k in K);ks=sorted(set(K));ix={k:i for i,k in enumerate(ks)};out=[]
 for row in source:
  if row['config']!='energy' or row['reg']!=.0001:continue
  co=[F(float(z))for z in row['control_coeff']];w=[F(float(z))for z in row['w_coeff']];c=tuple(co[ix[k]]for k in K);d=tuple(co[len(ks)+ix[k]]for k in K)
  S=sum(s);C0=sum(a*b for a,b in zip(c,s));C1=sum(a*b for a,b in zip(d,s))
  scalar={0:-w[0]+g*sum(k*v for k,v in zip(K,s))+2*sum(c)-2*sum(a*(k+r)*v for a,k,v in zip(c,K,s))-u*C0*S,2:-w[1]+2*sum(d)-2*sum(a*(k+r)*v for a,k,v in zip(d,K,s))-u*C0-u*C1*S,4:-w[2]-u*C1}
  q2={0:tuple(g*k-2*a*(k+r)-u*S*a-u*C0 for a,k in zip(c,K)),2:tuple(-2*b*(k+r)-u*a-u*S*b-u*C1 for a,b,k in zip(c,d,K)),4:tuple(-u*b for b in d)}
  q3={1:tuple(-u*a for a in c),3:tuple(-u*a for a in d)};q4={0:tuple(-u*a/3 for a in c),2:tuple(-u*a/3 for a in d)}
  b={};audit=[]
  for k,z in q2.items():
   a=[x*y for x,y in zip(z,s)];v=2*sum(x*x for x in a);f=3*v*v+48*sum(x**4 for x in a);b[2,k]=iv.sqrt(iv.sqrt(ivf(f)))
  for n,q in ((3,q3),(4,q4)):
   for k,z in q.items():
    b[n,k],rr=charge4(R,z,s,n);audit.append(dict(xpower=k,**rr))
  val=scalar4(scalar,1/m,0)+sum(z*iv.sqrt(iv.sqrt(ivf(normal_moment(4*k,1/m))))for (n,k),z in b.items())
  out.append(dict(held=row['held'],Gaussian_unweighted_L4_upper=up(val),block_audit=audit));print(out[-1],flush=True)
 (OUT/'R5_A_LOW_FLUX_BINARY_L4.json').write_text(json.dumps(dict(scope='exact rational charge-block Gaussian unweighted low polynomial r_b L4 upper, matched actual binary model',r=str(r),u=str(u),m=str(m),g=str(g),rows=out),indent=2)+'\n')
if __name__=='__main__':main()
