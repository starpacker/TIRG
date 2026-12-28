"""Exact matched binary weighted conditional bbar error, improved certified density.
Pure math; no physics. Reuses fixed old energy controls and existing exact Wick."""
from pathlib import Path
import sys,json,math,time
from collections import Counter
from fractions import Fraction as F
OUT=Path(__file__).resolve().parent;BASE=OUT.parent;sys.path.insert(0,str(BASE))
from passive_conditional_bbar_gaussian_exact import make_chaos,keys
from passive_conditional_bbar_charge_l4 import charge4,normal_moment,scalar4,ivf,up,iv
from passive_conditional_bbar_control import FieldStrang,PARAM,H
R=4;M=FieldStrang(R,PARAM[R][0],0,H).model;m=F(float(M.m[0]));r=F(float(M.rs[0]));u=F(float(M.u));g=F(float(M.g))
W=keys(R);kd={q:9*sum(a*a for a in q)for q in W};K=[kd[q]for q in W];s=tuple(1/(F(k)+m)for k in K);ks=sorted(set(K));ix={k:i for i,k in enumerate(ks)}
D={int(k):str(v) for k,v in json.load(open(OUT/'DENSITY.json'))['D'].items()}
def B_constants():
 counts=Counter(K);tri=Counter()
 for p in W:
  for q in W:
   t=tuple(a-b for a,b in zip(p,q))
   if t in kd:tri[tuple(sorted((kd[p],kd[q],kd[t])))]+=1
 return u*u*sum(F(n)/((a+r)*(b+r)*(c+r))for (a,b,c),n in tri.items()),u*u*sum(F(n)/(a+r)**2 for a,n in counts.items())
def main():
 t=time.process_time();B0,B1=B_constants();source=json.load(open(BASE/'R4_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];results=[]
 for row in source:
  if row['config']!='energy' or row['reg']!=.0001:continue
  co=[F(float(z))for z in row['control_coeff']];w=[F(float(z))for z in row['w_coeff']];c=tuple(co[ix[k]]for k in K);d=tuple(co[len(ks)+ix[k]]for k in K)
  n0,n1=make_chaos(R,c,d,m,w,g,r,u);S=sum(s);C0=sum(a*b for a,b in zip(c,s));C1=sum(a*b for a,b in zip(d,s))
  scalar={0:-w[0]+g*sum(k*v for k,v in zip(K,s))+2*sum(c)-2*sum(a*(k+r)*v for a,k,v in zip(c,K,s))-u*C0*S,2:-w[1]+2*sum(d)-2*sum(a*(k+r)*v for a,k,v in zip(d,K,s))-u*C0-u*C1*S,4:-w[2]-u*C1}
  q2={0:tuple(g*k-2*a*(k+r)-u*S*a-u*C0 for a,k in zip(c,K)),2:tuple(-2*b*(k+r)-u*a-u*S*b-u*C1 for a,b,k in zip(c,d,K)),4:tuple(-u*b for b in d)}
  q3={1:tuple(-u*a for a in c),3:tuple(-u*a for a in d)};q4={0:tuple(-u*a/3 for a in c),2:tuple(-u*a/3 for a in d)}
  b={}
  for k,z in q2.items():
   a=[v*t for v,t in zip(z,s)];v=2*sum(x*x for x in a);f=3*v*v+48*sum(x**4 for x in a);b[2,k]=iv.sqrt(iv.sqrt(ivf(f)))
  for n,q in ((3,q3),(4,q4)):
   for k,z in q.items():b[n,k],_=charge4(R,z,s,n)
  vals=[]
  for mult in (0,1):
   vals.append(scalar4(scalar,1/m,mult)+sum(z*iv.sqrt(iv.sqrt(ivf(normal_moment(4*(k+mult),1/m))))for (n,k),z in b.items()))
  L2=iv.sqrt(ivf(B0*sum(n0.values())+B1*sum(n1.values())))
  L4=iv.sqrt(ivf(B0)*vals[0]**2+ivf(B1)*vals[1]**2)
  bounds={p:up(iv.sqrt(iv.mpf(v))*iv.exp((1-iv.mpf(2)/p)*iv.ln(L2)+iv.mpf(2)/p*iv.ln(L4)))for p,v in D.items()}
  L2lo=iv.sqrt(ivf(sum(n0.values())));lowbounds={p:up(iv.sqrt(iv.mpf(v))*iv.exp((1-iv.mpf(2)/p)*iv.ln(L2lo)+iv.mpf(2)/p*iv.ln(vals[0])))for p,v in D.items()}
  z=dict(low_Gaussian_L2=up(L2lo),low_true_bound_by_p=lowbounds,low_true_best=min(lowbounds.values()),held=row['held'],Gaussian_weighted_L2_upper=up(L2),Gaussian_weighted_L4_upper=up(L4),true_Gibbs_weighted_error_by_p=bounds,true_bbar_source_error_upper=min(bounds.values()),Gaussian_unweighted_L4=up(vals[0]))
  results.append(z);print(z,flush=True)
 (OUT/'R4_BINARY_BBAR_ERROR_TIGHT.json').write_text(json.dumps(dict(scope='matched binary B0/B1 exact and fixed energy polynomial exact Gaussian moments charge L4; improved certified density interpolation; actual ||a-a_w|| upper only',r=str(r),u=str(u),m=str(m),g=str(g),B0=str(B0),B1=str(B1),rows=results,cpu=time.process_time()-t),indent=2)+'\n')
if __name__=='__main__':main()
