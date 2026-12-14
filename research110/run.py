from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research109/run.py').read_text().replace('exec(src)','pass'))
prep=src.split('def compress')[0]
exec(prep)
from scipy.special import gammaln
from scipy.integrate import quad
from numpy.polynomial import Chebyshev
rows=[]
def radial(x,sign,n):
 nodes=np.r_[12+12*np.cos(np.arange(7)*np.pi/6),1.2,4.7,9.3,11.,14.2,21.]
 b,F,H=mix_front(x)
 pol=[]
 for eps in [1,-1]:
  ys=x+d*b+d*g*sign*F+eps*std*nodes[:,None,None,None]*n
  c,G,J=mix_front(ys)
  back=x-ys-d*c
  e=ys-x-d*b
  A=H-J+(dot(e,e)-dot(back,back))/(4*d)
  p=Chebyshev.fit(nodes[:7],A[:7],6,domain=[0,24])
  assert np.max(abs(p(nodes)-A))<1e-9
  pol.append(p)
 def run(p):
  roots=p.roots()
  cuts=[0]+sorted(z.real for z in roots if abs(z.imag)<1e-8 and 0<z.real<24)+[24]
  def f(r):return -np.expm1(min(0.,p(r)))*np.exp(122*np.log(r)-r*r/2-60.5*np.log(2)-gammaln(61.5))
  return sum(quad(f,l,h,epsabs=1e-14,epsrel=1e-12)[0] for l,h in zip(cuts,cuts[1:]))
 v=[run(p) for p in pol]
 rows.append([*v,*pol[0].coef,*pol[1].coef])
 return np.log(np.mean(v))
src=src.replace('  for j in range(64):\n   b,F,H=mix_front(x)\n   mu=x+d*b+d*g*sb','  correction=0.\n  for j in range(64):\n   b,F,H=mix_front(x)\n   mu=x+d*b+d*g*sb')
src=src.replace('   hsum+=np.minimum(A,0) if take[j] else np.log(-np.expm1(np.minimum(A,0)))','''   if take[j]:
     hsum+=np.minimum(A,0)
    else:
     b0=mix_front(xs[j])[0]
     eta=edges[j][0][i:i+1]-xs[j]-d*b0
     n=eta/np.sqrt(dot(eta,eta))[0]
     ref=radial(xs[j],0,n)
     correction+=ref-np.log(-np.expm1((Hbase[j])))
     for kk in range(2):hsum[kk]+=radial(x[kk:kk+1],1-2*kk,n)
     continue''')
src=src.replace('r=[];e=[];','Hbase=[];r=[];e=[];').replace('   H0+=','   Hbase.append(A[0])\n   H0+=')
src=src.replace('np.r_[H0,hsum]','np.r_[H0+correction,hsum]').replace('np.r_[0,cost]','np.r_[0,cost]')
assert 'correction+=' in src
exec(src[src.index('def compress'):])
np.savetxt(here/'radial.txt',rows)
