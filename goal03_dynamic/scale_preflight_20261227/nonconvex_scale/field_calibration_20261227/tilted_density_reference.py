"""R5 actual frozen H passive Gibbs: exact 1D quartic reference x and
independent high Gaussian mass a. Positive BL hat bound on high conditional
moments, no physical acquisition. Directed NTT/convolution from prior cert."""
from pathlib import Path
import sys
P=Path(__file__).parent
sys.path.insert(0,str(P/'fn_field_R5_primal'))
from nested_BL_hat import groups_for,hat_kernel,initial_eps,conv,quant,SCALE,hi,lo,iv,I,F,K
from math import ceil
import time,json
r=F(-4462154872427011,2251799813685248);u=F(7505999378950827,4503599627370496);H=F(float(-7.704731877169397));K=[k for k in K if k>0]
def q(x):return I(F(x))
def highdet(a,c):
 z=I(F(1))
 for k in K:z*=q((F(k)+a)/(F(k)+c))
 return iv.sqrt(z)
def node_grid(p,a,c,step,Lout0=F(4)):
 # Same high BL staircase as old R5; hold final zero x until explicit quartic weight.
 A=(c+(p-1)*a-p*r)/2;U=p*u/24;G=A*A/(4*U);groups=groups_for(c)
 Lout=[Lout0];margin=8
 for mass,lam,cut,n in groups[:0:-1]:
  gap=F(ceil(hi(margin*iv.sqrt(q(mass))/q(step))))*step;Lout.append(Lout[-1]+gap)
 Lout.reverse();Lt=max(F(24),Lout[0]+F(4));assert Lt*Lt>=2*A/U
 values=None;prev_lam=None;prev_m=None;stats=[]
 for j,((mass,lam,cut,n),Lz)in enumerate(zip(groups,Lout)):
  nt=int(Lt/step);nz=int(Lz/step);assert nt*step==Lt and nz*step==Lz
  if j==0:
   eps=initial_eps(A,U,lam,step)
   f=[quant(min(iv.mpf(1),(iv.exp(q(lam*(A*(k*step)**2-U*(k*step)**4-G)))+eps).b))for k in range(-nt,nt+1)]
   tail=iv.exp(-q(lam*(U*Lt**4/2+G)))/q(lam*U*Lt**3)/iv.sqrt(2*iv.pi*q(mass))
  else:
   assert len(values)==2*nt+1 and lam>=prev_lam and Lt>Lz
   eps=q(step*step/(4*prev_m));power=q(lam/prev_lam)
   f=[quant(iv.exp(power*iv.ln(min(iv.mpf(1),(iv.mpf(v)+eps).b))))for v in values]
   gap=Lt-Lz;tail=2*iv.sqrt(q(mass)/(2*iv.pi))/q(gap)*iv.exp(-q(gap*gap/(2*mass)))
  mx=nt+nz;g=[quant(hat_kernel(k,mass,step))for k in range(mx+1)];ker=g[:0:-1]+g
  con,meta=conv(f,ker,2*nt,2*nz+1)
  values=[min(1.,hi(q(F(v,SCALE*SCALE))+tail))for v in con]
  stats.append(dict(cut=cut,variance=float(mass),lam=float(lam),tail=hi(tail),**meta));print('layer',j,cut,len(values),flush=True)
  Lt=Lz;prev_lam=lam;prev_m=mass
 return values,prev_lam,prev_m,A,U,G,stats
def run(p,a,c,step,Lx=F(4)):
 vals,lam,mass,A,U,G,stats=node_grid(p,a,c,step,Lx);n=int(Lx/step)
 eps=q(step*step/(4*mass));power=q(1/lam);S=sum(1/(F(k)+a)for k in K)
 d0=(a-r)*S/2-u*S*S/8;d2=-u*S/4
 # reference zero unnormalized q0=e^{−(r+uS/2)x²/2−ux⁴/24+Hx}.
 rx=r+u*S/2;assert rx>0
 det=highdet(a,c)
 # To avoid huge cancellation and preserve directed cell enclosure, evaluate q0*upper
 # directly on intervals. Even BL high grid, use both signs for tilted q0.
 Zlo=I(0);raw=I(0)
 for j in range(-n,n):
  x=iv.mpf([q(j*step).a,q((j+1)*step).b]);x2=x**2
  zlog=-q(rx)*x2/2-q(u)*x2*x2/24+q(H)*x
  Zlo+=q(step)*iv.exp(zlog).a
  h=min(iv.mpf(1),(iv.mpf(max(vals[j+n],vals[j+n+1]))+eps).b)
  # q0 * exp(-p d(x) - A x² + U x^4 + G) * BL_norm
  expo=zlog-q(p*d0)-q(p*d2+A)*x2+q(U)*x2*x2+q(G)+power*iv.ln(h)
  # On tails inside box choose elementary quadratic upper (valid if precision positive)
  if (q(min(K)+(1-p)*a+p*r)+q(p*u/6)*x2).a>0:
   den=I(1)
   # merge degenerate shells
   from collections import Counter
   for k,mult in Counter(K).items():den*= (q(F(k)+a)/(q(F(k)+(1-p)*a+p*r)+q(p*u/6)*x2))**(I(mult)/2)
   alt=iv.exp(zlog-q(p*d0)-q(p*d2)*x2)*den
   raw+=q(step)*min((det*iv.exp(expo)).b,alt.b)
  else:raw+=q(step)*(det*iv.exp(expo)).b
 # |x|>=Lx: elementary quartic Jensen W<=((a-r)/2-u*x²/12)||y||²,
 # once its coefficient<=0, Eν exp(pW)<=1; remaining q0 exp(-pd) log = -u x^4/24+B x²+Hx-pd0.
 # If coefficient not yet <=0, integrate remaining compact analytically by cell
 # with determinant bound; starting at Lx=4 satisfies for a≤6,r≈−2? a-r<=8,
 # x² threshold 6(a-r)/u≈28.8, so extend bound through 8.
 tailstart=F(8);nb=int(tailstart/step)
 for j in list(range(-nb,-n))+list(range(n,nb)):
  x=iv.mpf([q(j*step).a,q((j+1)*step).b]);x2=x*x
  log=-q(rx)*x2/2-q(u)*x2*x2/24+q(H)*x-q(p*d0)-q(p*d2)*x2
  d=I(1)
  from collections import Counter
  for k,mult in Counter(K).items():
   den=q(F(k)+(1-p)*a+p*r)+q(p*u/6)*x2
   assert den.a>0,(p,a,j)
   d*= (q(F(k)+a)/den)**(I(mult)/2)
  raw+=q(step)*iv.exp(log).b*d.b
  # improve q0 normalization lower for same cells
  Zlo+=q(step)*iv.exp(-q(rx)*x2/2-q(u)*x2*x2/24+q(H)*x).a
 # bound ∫ e^{-u x^4/24+B x²+|H|x-pd0} by tangent at 8
 assert (a-r)/2-u*tailstart**2/12<=0
 b=-(rx/2)-p*d2
 slope=-u*tailstart**3/6+2*b*tailstart+abs(H)
 assert slope<0 and -u*tailstart**2/2+2*b<0
 tail=2*iv.exp(q(-u*tailstart**4/24+b*tailstart**2+abs(H)*tailstart-p*d0))/q(-slope)
 raw+=tail
 # Jensen conditional centered W−E W gives Z >=1. Zlo is zero ref normalization.
 M=raw/Zlo;D=iv.exp(iv.ln(M)/p)
 o=dict(scope='exact binary passive tilted Gibbs comparator: 1D quartic reference x with actual H and independent high Gaussian a, conditional high BL hat upper; no data',p=p,a=str(a),c=str(c),step=str(step),H=str(H),Lx=str(Lx),high_S=float(S),Zref_lower=lo(Zlo),raw_upper=hi(raw),normalizer_w_lower=1.,Lp_density_upper=hi(D),tail_upper=hi(tail),layers=stats)
 if p==2:o['CV_upper']=hi(iv.sqrt(M-1))
 (P/f'R5_TILTED_DENSITY_P{p}_{str(a)}_{str(c)}_{step.denominator}.json').write_text(json.dumps(o,indent=2)+'\n');print('FINAL',o,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),F(sys.argv[2]),F(sys.argv[3]),F(sys.argv[4]))
