"""Directed pointwise bound for signed gate derivative on exact rational Fourier lines."""
from mh_weak_B_gate_signed_line import *
from math import factorial
def to_hermite(poly):
 # z^j = sum_{l=0}^{floor(j/2)} j!/[2^l l! (j-2l)!] H_{j-2l}(z)
 a=[I(0) for _ in poly]
 for j,c in enumerate(poly):
  for l in range(j//2+1):
   a[j-2*l]+=c*(factorial(j)//(2**l*factorial(l)*factorial(j-2*l)))
 return a
def min_upper(a,b):
 return a.b if a.b<=b.b else b.b
def envelopes(c,cs):
 # cs already multiplied by ||f||/sigma in signed_poly.
 a=to_hermite(c);Pvar=sum(factorial(j)*cs[j-1]**2 for j in range(1,4))
 v=sum(factorial(j)*a[j]**2 for j in range(1,len(a)))
 odd=sum(factorial(j)*a[j]**2 for j in range(1,len(a),2))
 vhi=min_upper(v,I('.25'));ohi=min_upper(odd,vhi)
 basic=iv.sqrt(Pvar.b*vhi)
 # Split odd/even, but avoid an uncertain maximizing allocation:
 # |odd inner| <= sqrt(Podd*Var odd); |even inner| <= sqrt(Peven*Var even).
 # Optimize t in [0,ohi] with upper P variances and total vhi.
 po=(cs[0]**2+6*cs[2]**2).b;pe=(2*cs[1]**2).b
 if (po+pe).b==0: split=I(0)
 else:
  t0=vhi*po/(po+pe);t=min_upper(ohi,t0)
  # t chosen by directed upper; if close to optimal, use Cauchy fallback.
  split=iv.sqrt(po*t)+iv.sqrt(pe*(vhi-t))
  if t0.a<=ohi.b:split=basic
 # Direct IBP bound E |k W ell'| <= ||kW||2 ||ell'||2.
 da=to_hermite(deriv(c));vd=sum(factorial(j)*z**2 for j,z in enumerate(da))
 dr=iv.sqrt((cs[0]**2+cs[1]**2+2*cs[2]**2)*vd)
 return basic,split,dr,iv.sqrt(v)
if __name__=='__main__':
 x={(0,0,0):F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11)),((1,1,0),F(1,9))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 f=force(x);fn=rdot(f,f);Gx=G(x);d={p:F(1 if (sum(abs(v)for v in p)+abs(p[0]))%2 else -1,21)for p in S}
 d=sm((d,1),(f,-rdot(d,f)/fn));assert rdot(d,f)==0
 from mh_hold_score_interval_line import h as hr
 records=[]
 for scale in (F(1),F(0)):
  y0=sm((x,1),(Gx,-hr),(d,scale));co=coeffs(x,y0,f,Gx);kap=iv.sqrt(ivrat(2*hr/fn));c=[ivrat(q)*kap**i for i,q in enumerate(co)]
  P,cs=signed_poly(x,y0,f,kap);b=envelopes(c,cs)
  # Compare to earlier strict integrated signed result, exact same input.
  records.append(dict(scale=float(scale),basic_upper=bounds(b[0])[1],parity_upper=bounds(b[1])[1],derivative_upper=bounds(b[2])[1],ell_std_upper=bounds(b[3])[1]))
 out=dict(scope='pointwise directed upper only; not a population integral',rows=records)
 (HERE/'MH_WEAK_B_GATE_VARIANCE_INTERVAL.json').write_text(json.dumps(out,indent=2)+'\n')
 print(out)
