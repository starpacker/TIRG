"""Exact binary model low surrogate norm using parent's exact rational Wick engine.
No physical observations. Q contraction applies to true low flux."""
from pathlib import Path
import sys,json,hashlib,math
from fractions import Fraction as F
from mpmath import iv
OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent.parent))
from passive_conditional_bbar_gaussian_exact import make_chaos,keys
from passive_conditional_bbar_control import FieldStrang,PARAM,H
OUT=Path(__file__).resolve().parent;BASE=OUT.parent.parent;M=FieldStrang(5,PARAM[5][0],0,H).model
iv.dps=50
def ivf(x):return iv.mpf(x.numerator)/x.denominator
def up(x):return math.nextafter(float(x.b),math.inf)
R=5;m=F(float(M.m[0]));r=F(float(M.rs[0]));u=F(float(M.u));g=F(float(M.g));ks=sorted(set(9*sum(x*x for x in q)for q in keys(5)));ix={k:i for i,k in enumerate(ks)}
D={2:'1.205727436382',4:'1.532160859907',6:'1.995267486160',8:'2.778613830253'} # latest cross-bound verified improved grouped norms
def main():
 j=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];out=[]
 for z in j:
  if z['config']!='energy' or z['reg']!=.0001:continue
  c0=[F(float(v))for v in z['control_coeff']];w=[F(float(v))for v in z['w_coeff']]
  c=tuple(c0[ix[9*sum(x*x for x in q)]]for q in keys(R));d=tuple(c0[len(ks)+ix[9*sum(x*x for x in q)]]for q in keys(R))
  n0,n1=make_chaos(R,c,d,m,w,g,r,u)
  L2=iv.sqrt(ivf(sum(n0.values())))
  h={}
  for p,den in D.items():
   q=iv.mpf(2*p)/iv.mpf(p-1);Lq=iv.sqrt(sum(ivf(v)*(q-1)**n for n,v in n0.items()));h[str(p)]=up(iv.sqrt(iv.mpf(den))*Lq)
  out.append(dict(held=z['held'],Gaussian_L2_upper=up(L2),Gaussian_variance_by_chaos={str(n):up(ivf(v))for n,v in n0.items()},true_Gibbs_L2_upper_by_p=h,true_Gibbs_L2_upper=min(h.values())))
  print(out[-1],flush=True)
 (OUT/'R5_A_LOW_FLUX_BINARY_NORM.json').write_text(json.dumps(dict(scope='exact rational Gaussian binary model low polynomial surrogate; true Q norm upper; density p bounds as in peer HODGE_CROSS_BOUND source',r=str(r),u=str(u),m=str(m),g=str(g),rows=out),indent=2)+'\n')
if __name__=='__main__':main()
