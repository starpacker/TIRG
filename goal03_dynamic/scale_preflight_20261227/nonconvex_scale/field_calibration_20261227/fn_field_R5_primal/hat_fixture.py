"""Independent analytic Gaussian and hat integral fixtures, no physical model."""
from nested_BL_hat import *
import mpmath as mp
mp.mp.dps=60
def m(x):return mp.mpf(x.numerator)/x.denominator
def toy(m0,step,a0):
 nt=int(F(8)/step);nz=int(F(2)/step);xx=[k*step for k in range(-nt,nt+1)]
 # g''≤2a (exact for exp(-a x²)), interpolation add a Δ²/4
 f=[quant(min(iv.mpf(1),(iv.exp(-I(a0*x*x))+I(a0*step*step/4)).b))for x in xx]
 mx=nt+nz;g=[quant(hat_kernel(k,m0,step))for k in range(mx+1)];ker=g[:0:-1]+g
 y,meta=conv(f,ker,2*nt,2*nz+1)
 gap=F(6);tail=2*iv.sqrt(I(m0)/(2*iv.pi))/I(gap)*iv.exp(-I(gap*gap/(2*m0)))
 for k,z in zip(range(-nz,nz+1),y):
  exact=iv.exp(-I(a0*(step*k)**2/(1+2*a0*m0)))/iv.sqrt(I(1+2*a0*m0))
  upper=I(F(z,SCALE*SCALE))+tail;assert upper.b>=exact.b
 for k in (-8,-3,0,1,7):
  center=m(k*step);d=m(step);v=m(m0)
  q=mp.quad(lambda t: (1-abs(t-center)/d)*mp.exp(-t*t/(2*v))/mp.sqrt(2*mp.pi*v),[center-d,center,center+d])
  assert mp.mpf(hi(hat_kernel(k,m0,step)))>=q
 return dict(variance=str(m0),step=str(step),quadratic=str(a0),analytic_nodes=2*nz+1,hat_integral_checks=5,**meta)
if __name__=='__main__':
 j=[toy(m0,step,a0)for m0 in [F(1,10),F(4,5),F(3)]for step in [F(1,20),F(1,40)]for a0 in [F(1,10),F(3)]]
 (Q/'HAT_FIXTURE.json').write_text(json.dumps(dict(scope='analytic Gaussian convolution exact interval upper checks and independent numerical hat integral sanity',rows=j,total_analytic_nodes=sum(x['analytic_nodes']for x in j)),indent=2)+'\n')
 print(len(j),sum(x['analytic_nodes']for x in j),flush=True)
