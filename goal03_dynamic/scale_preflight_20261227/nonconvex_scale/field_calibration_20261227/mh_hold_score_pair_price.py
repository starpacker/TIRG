"""No-denominator antithetic scalar hold-score bound for original actual MH.
Mathematical line fixtures only; not a population KL upper."""
from mh_hold_score_force_line import *
from mh_hold_score_interval_line import F,S as S0,force,G,sm,dot as ddot,coeffs,ivrat,iv,I
def bound(c):
 def f(z):
   a=-np.expm1(min(0.,polyval(z,c)));b=-np.expm1(min(0.,polyval(-z,c)))
   return z*z*phi(z)*(a-b)**2/(a+b) if a+b else 0.
 roots=polyroots(c);cut=[0.]+sorted({abs(float(z.real)) for z in roots if abs(z.imag)<1e-8 and 0<abs(z.real)<10})+[10.]
 val=sum(quad(f,a,b,epsabs=1e-14,epsrel=1e-9)[0]for a,b in zip(cut[:-1],cut[1:]))
 # Gaussian tail upper of z² * phi(z) * (beta+ + beta-).
 tail=2*(10*phi(10)+ndtr(-10))
 return val+tail
def main():
 x={(0,0,0):F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11))]:
   x[p]=z;x[tuple(-t for t in p)]=z
 f=force(x);fn=ddot(f,f);Gx=G(x)
 d={p:F(1 if (sum(abs(v) for v in p)+abs(p[0]))%2 else -1,21) for p in S0};d=sm((d,1),(f,-ddot(d,f)/fn));assert ddot(d,f)==0
 rows=[]
 for scl in (F(1),F(1,2),F(0)):
   y0=sm((x,1),(Gx,-F(1,1000)),(d,scl));co=coeffs(x,y0,f,Gx);kap=math.sqrt(float(F(2,1000)/fn));c=np.array([float(z)*kap**i for i,z in enumerate(co)])
   r,n,ib,_,_=integ(c);p=bound(c)
   odd=math.sqrt(2/math.pi)*(2*abs(c[1])+8*abs(c[3])+48*abs(c[5]))
   # Weighted Cauchy and Lipschitz: direct price ≤ antithetic price ≤ odd coefficient envelope.
   assert n*n/r<=p+1e-18<=odd+1e-15
   rows.append(dict(perp_scale=float(scl),R=r,N=n,integrated_price=n*n/r,antithetic_upper_display=p,odd_polynomial_upper_display=odd,ratio_antithetic=p/(n*n/r),ratio_odd=odd/(n*n/r)))
 out=dict(scope='conditional one-dimensional mathematical line, exact formula with ordinary numerical displays; not a population bound',rows=rows)
 (HERE/'MH_HOLD_SCORE_PAIR_PRICE_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
