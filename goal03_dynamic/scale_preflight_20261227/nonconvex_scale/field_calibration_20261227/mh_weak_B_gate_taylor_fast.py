"""Directed high-order signed force-line gate integral.
Exact rational fixtures, root-safe cell subdivision, rigorous Cauchy Taylor remainder.
"""
from mh_weak_B_gate_signed_line import *
from math import comb
from time import perf_counter
def transform(c,m,r):
 # q(m+r*t)
 out=[]
 for j in range(len(c)):
  out.append(sum(c[k]*comb(k,j)*m**(k-j)*r**j for k in range(j,len(c))))
 return out
def mul(A,B):
 res=[I(0)]*(len(A)+len(B)-1)
 for i,x in enumerate(A):
  for j,y in enumerate(B):res[i+j]+=x*y
 return res
def poly_range(c):
 rad=sum(abs(q).b for q in c[1:]);return c[0]+rng(-rad,rad)
def integrate_exp(q,p,order=32):
 """Integral on [-1,1] of P(t) exp(q(t)); Cauchy series after q0 separated."""
 u=q[1:];aa=[I(1)]
 for j in range(1,order+1):
  aa.append(sum((k*u[k-1])*aa[j-k]for k in range(1,min(j,len(u))+1))/j)
 # multiply only even terms in integral, no polynomial convolution needed
 c=I(0)
 for j,v in enumerate(p):
  for i,a in enumerate(aa):
   if (i+j)%2==0:c+=2*v*a/(i+j+1)
 # Complex Cauchy remainder: sum |a_k| ≤ exp(sum|q_j|rho^j)*rho^-N/(rho-1)
 candidates=[]
 for rho in (2,3,4,5):
  B=sum(abs(q[k]).b*I(rho)**k for k in range(1,len(q)))
  candidates.append(iv.exp(B)*I(rho)**(-order)/(rho-1))
 tail0=min(candidates,key=lambda z:float(z.b)).b
 rad=2*sum(abs(v).b for v in p)*tail0
 return iv.exp(q[0])*(c+rng(-rad,rad))
def fast_integrate(c,p,tol=1e-11,L=10,order=32):
 # Directed endpoint splitting; exact p and c coefficients allowed as intervals.
 stack=[(F(i),F(i+1),0)for i in range(-L,L)]
 value=I(0);counts=[0,0,0,0];maxwidth=0.
 target=I(str(tol))
 while stack:
  a,b,depth=stack.pop();m=ivrat((a+b)/2);r=ivrat((b-a)/2);q=transform(c,m,r);pp=transform(p,m,r)
  rg=poly_range(q)
  if rg.a>=0:counts[0]+=1;continue
  if rg.b<0:
   exp0=[-m*m/2,-m*r,-r*r/2]
   exp1=q.copy()
   for i,z in enumerate(exp0):exp1[i]+=z
   val=r*(integrate_exp(exp0,pp,order)-integrate_exp(exp1,pp,order))/iv.sqrt(2*iv.pi)
   # tolerance allocation to accepted cells by length (sum lengths ≤2L)
   if val.delta.b < target*ivrat((b-a)/F(2*L)):
    value+=val;counts[1]+=1;maxwidth=max(maxwidth,float(val.delta.b));continue
  else:
   # At root crosses, use true signed interval range: beta ≤ min(1, -ell_lower).
   zz=rng(ivrat(a),ivrat(b));bb=min(I(1),abs(rg.a));bound=2*r*poly_range(pp)*dens(zz)*rng(I(0),bb)
   if bound.delta.b<target*ivrat((b-a)/F(2*L)) or depth>=30:
    value+=bound;counts[2]+=1;maxwidth=max(maxwidth,float(bound.delta.b));continue
  if depth>=30:raise ValueError('polynomial interval precision floor at requested tolerance')
  m0=(a+b)/2;stack.extend(((a,m0,depth+1),(m0,b,depth+1)));counts[3]+=1
 tailbound=2*sum(abs(c0)*tail(k,L)for k,c0 in enumerate(p));value+=rng(-tailbound,tailbound)
 return value,counts,maxwidth
def make_lines():
 x={(0,0,0):F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11)),((1,1,0),F(1,9))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 f=force(x);fn=rdot(f,f);Gx=G(x);d={p:F(1 if(sum(abs(v)for v in p)+abs(p[0]))%2 else -1,21)for p in S}
 d=sm((d,1),(f,-rdot(d,f)/fn))
 from mh_hold_score_interval_line import h as hr
 for scale in(F(1),F(0)):
  y0=sm((x,1),(Gx,-hr),(d,scale));co=coeffs(x,y0,f,Gx);kap=iv.sqrt(ivrat(2*hr/fn));c=[ivrat(q)*kap**i for i,q in enumerate(co)]
  P,cs=signed_poly(x,y0,f,kap)
  yield scale,c,P
if __name__=='__main__':
 old=json.loads((HERE/'MH_WEAK_B_GATE_SIGNED_LINE.json').read_text()) if 'HERE' in globals() else json.loads(Path('MH_WEAK_B_GATE_SIGNED_LINE.json').read_text())
 out=[]
 for j,(scale,c,p)in enumerate(make_lines()):
  t=perf_counter();v,cnt,mw=fast_integrate(c,p);elapsed=perf_counter()-t
  a,b=old['rows'][j]['direct_signed_interval'];assert float(v.a)<=b and float(v.b)>=a
  r=dict(scale=float(scale),interval=bounds(v),prior_interval=[a,b],cells=cnt,runtime_s=elapsed,max_cell_width=mw);out.append(r);print(r,flush=True)
 (Path(__file__).parent/'MH_WEAK_B_GATE_TAYLOR_FAST.json').write_text(json.dumps(dict(scope='exact rational original MH individual signed force line Cauchy Taylor interval, no population estimate',rows=out),indent=2)+'\n')
