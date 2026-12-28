"""Root-independent O(delta^2) deterministic quadrature error for signed cubic beta*Gaussian.
Uses BV derivative with at most six gate kink jumps. Mathematical lines only."""
from mh_weak_B_gate_taylor_fast import *
from math import factorial,nextafter,inf
def addpoly(a,b):
 s=[I(0)]*max(len(a),len(b))
 for j,x in enumerate(a):s[j]+=x
 for j,x in enumerate(b):s[j]+=x
 return s
def vl(a,k):return [I(0)]*k+a
def gauss_derivative(p):return addpoly(deriv(p),[-x for x in vl(p,1)])
def abs_moment(k):
 if k==0:return I(1)
 if k==1:return iv.sqrt(2/iv.pi)
 return (k-1)*abs_moment(k-2)
def l1_poly(p):return sum(abs(c).b*abs_moment(i)for i,c in enumerate(p))
def sup_gauss_poly(p):
 ph0=1/iv.sqrt(2*iv.pi);val=I(0)
 for k,c in enumerate(p):
  val+=abs(c).b*(ph0 if k==0 else iv.exp(-I(k)/2)*I(k)**(I(k)/2)*ph0)
 return val
def BV(c,p):
 # g'' on negative ell: beta (P phi)'' + 2 beta' (P phi)' + beta'' P phi.
 # beta <= |ell|, |beta'|<=|ell'|, |beta''|<=|ell''|+ell'^2.
 ap=gauss_derivative(p);app=gauss_derivative(ap);d=deriv(c);dd=deriv(d)
 # Need absolute convolution majorant: products can combine signs exactly since integrand magnitude.
 smooth=l1_poly(mul(c,app))+2*l1_poly(mul(d,ap))+l1_poly(mul(dd,p))+l1_poly(mul(mul(d,d),p))
 # beta' jump at root: at most 6 roots, including tangencies only nonzero if sign changes.
 jump=6*sup_gauss_poly(mul(p,d))
 return smooth+jump
def certified_midpoint(c,p,N,L=10):
 step=ivrat(F(2*L,N));s=I(0)
 for j in range(N):
  z=ivrat(F(-L)+F(2*L*j+L,N));ell=pv(c,z)
  # clipped exponential evaluates beta precisely on either interval endpoint.
  b=rng(1-iv.exp(min(I(0),ell.b)),1-iv.exp(min(I(0),ell.a)))
  s+=pv(p,z)*b*dens(z)*step
 err=BV(c,p)*step*step/8
 tailbound=2*sum(abs(c0)*tail(k,L)for k,c0 in enumerate(p))
 return s+rng(-err-tailbound,err+tailbound),err
def test():
 out=[]
 old=json.loads(Path('MH_WEAK_B_GATE_SIGNED_LINE.json').read_text())
 for j,(scale,c,p)in enumerate(make_lines()):
  bv=BV(c,p);rows=[]
  for n in (128,512,2048):
   tt=perf_counter();v,e=certified_midpoint(c,p,n);dt=perf_counter()-tt
   a,b=old['rows'][j]['direct_signed_interval'];assert float(v.a)<=b and float(v.b)>=a
   rows.append(dict(cells=n,interval=bounds(v),error_upper=nextafter(float(e.b),inf),runtime_s=dt))
  r=dict(scale=float(scale),BV_upper=nextafter(float(bv.b),inf),rows=rows);print(r,flush=True);out.append(r)
 (Path(__file__).parent/'MH_WEAK_B_GATE_MIDPOINT_BV.json').write_text(json.dumps(dict(scope='strict signed gate 1D midpoint BV remainder at exact rational line; not outer population',rows=out),indent=2)+'\n')
if __name__=='__main__':test()
