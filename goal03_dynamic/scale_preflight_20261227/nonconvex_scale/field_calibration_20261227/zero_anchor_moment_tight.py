"""Tighter anchored-reference Lp by conditional Ψ bounds, density CV center,
true quartic tail. No new physical data."""
from zero_anchor_virial import *
bins=json.loads(Path('R5_ZERO_ANCHOR_a3_c23-10_500.json').read_text())['bins'];D2=I('1.205727436382')
def bound(x):
 # cumulative |Ψ'| with conditional BL for central x intervals, else global.
 # x is positive interval; monotonic bound via right endpoint.
 t=x.b;val=I(0)
 for z in bins:
  l,b=map(F,z['abs_x_interval']);a0=q(l);b0=q(b)
  if t<=a0.a:break
  dlow=q(H)+q(g)*sum(q(n*k)/(q(A[k])+q(B)*b0*b0)for k,n in C.items())
  low0=max(dlow.a,I(str(nextafter(z['Psi_prime_interval'][0],-inf))).a)
  high0=min(q(upper_derivative).b,I(str(nextafter(z['Psi_prime_interval'][1],inf))).b)
  val+=(min(t,b0.b)-a0.a)*max(abs(low0),abs(high0))
 if t>4:
  # global derivative bound from Cramér, monotone worst on [4,t].
  dlow=q(H)+q(g)*sum(q(n*k)/(q(A[k])+q(B)*t*t)for k,n in C.items())
  val+=(t-4)*max(abs(dlow.a),abs(q(upper_derivative).b))
 l,h=psi(x);global_v=max(abs(l.a),abs(l.b),abs(h.a),abs(h.b))
 return min(val.b,global_v)
def cm1(z):return (iv.exp(z)+iv.exp(-z))/2-1
def main():
 ps=(2,4,6,8);step=F(1,125);L=F(8);cuts=[F(2),F(3),F(4),F(5),F(6)];n=int(L/step)
 sq={p:I(0)for p in ps};tail={p:I(0)for p in ps};prefix={p:{}for p in ps};point={p:{}for p in ps}
 for j in range(n):
  x=I([q(j*step).a,q((j+1)*step).b]);v=bound(x);den=density(x);norm=iv.sqrt(q(a)/(2*iv.pi))*iv.exp(-q(a)*x**2/2)
  for p in ps:
   c=cm1(I(p)*v).b;sq[p]+=2*q(step)*norm.b*c*c;tail[p]+=2*q(step)*den.b*c
   if F(j+1)*step in cuts:prefix[p][F(j+1)*step]=sq[p];point[p][F(j+1)*step]=tail[p]
 # Gaussian direct integration central option and true tail. Tail outside8 use tighter Ψ(8)+|H|(x−8)
 coef=max(abs(H),abs(upper_derivative));det=I(1);vL=bound(q(L))
 for k,n0 in C.items():det*=(q(F(k)+a)/q(F(k)+r+u*L*L/6))**(I(n0)/2)
 pre=iv.sqrt(q(a)/(2*iv.pi))/I('1414.740410065675')*det
 out=[]
 for p in ps:
  slope=-r*L-u*L**3/6+p*coef;assert slope<0
  rt=2*pre*iv.exp(q(-r*L*L/2-u*L**4/24)+I(p)*vL)/q(-slope)
  opts=[]
  for c in cuts:
   # subtract prefix with lower endpoints to ensure tail bound; all terms are outward interval
   rem=I([0,max(I(0).b,(tail[p]-point[p][c]).b)])
   val=I(1)+D2*iv.sqrt(prefix[p][c])+rem+rt
   opts.append((up(iv.exp(iv.ln(val)/p)),str(c)))
  best=min(opts);row=dict(p=p,Lp_upper=best[0],cut=best[1],options=opts,tail_upper=up(rt));out.append(row);print(row,flush=True)
 Path('R5_ZERO_ANCHOR_MOMENT_TIGHT.json').write_text(json.dumps(dict(scope='strict R5 reference with conditional active zero mean Ψ, not active stationary density',rows=out),indent=2)+'\n')
if __name__=='__main__':main()
