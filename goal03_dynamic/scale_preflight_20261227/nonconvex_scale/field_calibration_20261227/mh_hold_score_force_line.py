"""Original true MH rejection conditional first score: integrate scalar force direction.
Deterministic Fourier fixtures and mathematical Gaussian cubature only, no physical acquisitions.
"""
from mh_augmented_direction_covariance import *
from scipy.special import ndtr,ndtri
from scipy.integrate import quad
from scipy.stats import qmc
from numpy.polynomial.polynomial import polyval,polyroots,polyder
from numpy.polynomial.hermite_e import hermegauss
phi=lambda t:np.exp(-.5*t*t)/np.sqrt(2*np.pi)
L=10.
def realvec(v):
    z=np.zeros(123,complex);z[61]=v[0];z[62:]=(v[1::2]+1j*v[2::2])/np.sqrt(2);z[:61]=z[62:][::-1].conj();return z
def coords(z):
    v=np.empty(123);v[0]=z[61].real;v[1::2]=np.sqrt(2)*z[62:].real;v[2::2]=np.sqrt(2)*z[62:].imag;return v
def sqpoly(vecs,weights=None):
    res=np.zeros(2*len(vecs)-1)
    for i,v in enumerate(vecs):
      for j,w in enumerate(vecs):
        res[i+j]+=dot(v,w if weights is None else weights*w)
    return res
def gate_poly(x,y0,e,G,U):
    # y=y0+e z, all coefficients from the actual Fourier drift and energy; no fitted polynomial.
    Y=field(y0);E=field(e)
    Gy=[Q*y0+proj(Y**3)/6,Q*e+proj(Y**2*E)/2,proj(Y*E**2)/2,proj(E**3)/6]
    Uy=np.zeros(7);Uy[:3]=.5*sqpoly([y0,e],Q)
    for j in range(5):Uy[j]+=math.comb(4,j)*np.mean(Y**(4-j)*E**j)/24
    R=[x-y0+h*Gy[0],-e+h*Gy[1],h*Gy[2],h*Gy[3]]
    F=[y0-x+h*G,e]
    out=-Uy;out[0]+=U;out-=sqpoly(R)/(4*h);out[:3]+=sqpoly(F)/(4*h)
    return out
def integ(c):
    # splits at actual polynomial's gate-kink roots; numerical display only.
    dc=polyder(c);rr=polyroots(c)
    cut=[-L]+sorted([float(z.real) for z in rr if abs(z.imag)<1e-8 and -L<z.real<L])+[L]
    r=n=ib=0.;err=0.;neg=[]
    for a,b in zip(cut[:-1],cut[1:]):
      if polyval(.5*(a+b),c)>=0:continue
      neg.append((a,b))
      def beta(z):return -np.expm1(min(0.,polyval(z,c)))
      q,er=quad(lambda z:phi(z)*beta(z),a,b,epsabs=2e-13,epsrel=2e-11);r+=q;err+=er
      q,er=quad(lambda z:z*phi(z)*beta(z),a,b,epsabs=2e-13,epsrel=2e-11);n+=q;err+=er
      q,er=quad(lambda z:-phi(z)*np.exp(min(0.,polyval(z,c)))*polyval(z,dc),a,b,epsabs=2e-13,epsrel=2e-11);ib+=q;err+=er
    return r,n,ib,err,len(neg)
def exact_grid_envelope(c,D=4096):
    # Valid mathematical enclosure for any given exact c by centered Taylor
    # bounds on each interval, with analytic normal zeroth and first mass.
    # This implementation uses ordinary float bounds, not directed rounding.
    x=np.linspace(-L,L,D+1);mid=(x[1:]+x[:-1])/2;delta=L/D
    val=polyval(mid,c);rad=0.;dd=c.copy()
    for j in range(1,len(c)):
      dd=polyder(dd);rad=rad+np.abs(polyval(mid,dd))*delta**j/math.factorial(j)
    blo=-np.expm1(np.minimum(0.,val+rad));bhi=-np.expm1(np.minimum(0.,val-rad))
    mass=np.diff(ndtr(x));z_mass=phi(x[:-1])-phi(x[1:]);assert np.all(blo<=bhi)
    lo=np.sum(mass*blo);hi=np.sum(mass*bhi)+2*ndtr(-L)
    nl=np.sum(np.minimum(z_mass*blo,z_mass*bhi))-2*phi(L);nh=np.sum(np.maximum(z_mass*blo,z_mass*bhi))+2*phi(L)
    return lo,hi,nl,nh
def run():
  roots=(117,314)
  fixtures=[state(3,.15),state(6,.51)]
  # A deterministic centered Gaussian-size state, not an acquired Gibbs draw.
  zz=np.sin(np.arange(123)*.544)+np.cos(np.arange(123)*.277)
  fixtures.append(realvec(zz)/np.sqrt(Q+.7))
  data=[]
  hg={m:hermegauss(m) for m in (16,32,64)}
  for i,x in enumerate(fixtures):
    G,f,U=model(x);nf=np.sqrt(dot(f,f));ef=f/nf;e=math.sqrt(2*h)*ef
    # Orthogonal complement basis: Householder maps e0 to force unit vector.
    efreal=coords(ef);v=np.eye(123)[0]-efreal;V=np.eye(123)-2*np.outer(v,v)/np.dot(v,v)
    assert np.max(abs(V[:,0]-efreal))<1e-12
    ss=h/2*nf*nf;std=math.sqrt(ss);rows=[]
    for root in roots:
      Z=ndtri(qmc.Sobol(122,scramble=True,seed=root).random_base2(6)) @ V[:,1:].T
      raw=[];rb=[];ghs=[];polyerr=[];ibperr=[];enverr=[];width=[];quadrature_err=[]
      for j,w in enumerate(Z):
        y0=x-h*G+math.sqrt(2*h)*realvec(w);c=gate_poly(x,y0,e,G,U)
        if j<4:
          for t in (-3,-.7,0.,.9,3.):
            polyerr.append(abs(polyval(t,c)-loggate(x,y0+t*e)))
        R,S,I,err,nneg=integ(c);rb.append([R,S]);ibperr.append(abs(S-I));quadrature_err.append(err)
        if j<8:
          lo,hi,nl,nh=exact_grid_envelope(c)
          enverr.append(max(0.,lo-R,R-hi,nl-S,S-nh));width.append((hi-lo,nh-nl))
        tmp=[]
        for m,(z,ww) in hg.items():
          be=-np.expm1(np.minimum(0.,polyval(z,c)));ww=ww/np.sqrt(2*np.pi);tmp.append([ww@be,ww@(be*z)])
        ghs.append(tmp)
        # deliberately independent scalar sampling for comparative mathematical variance only
        t=ndtri(((j*29)%64+.5)/64)
        be=-np.expm1(min(0.,polyval(t,c)));raw.append([be,t*be])
      rb=np.array(rb);raw=np.array(raw);gg=np.array(ghs);mean=rb.mean(0)
      assert max(polyerr)<1e-10 and max(ibperr)<2e-10 and max(enverr)<1e-10
      rows.append(dict(root=root,mathematical_transverse_nodes=len(Z),hold_prob=mean[0],hold_score=float(std*mean[1]/mean[0]),hold_numerator=float(std*mean[1]),max_gate_polynomial_error=max(polyerr),max_IBP_error=max(ibperr),max_quad_reported_error=max(quadrature_err),max_grid_display_violation=max(enverr),median_grid_width=np.median(width,axis=0).tolist(),integrand_sd=rb.std(0,ddof=1).tolist(),scalar_rank_integrand_sd=raw.std(0,ddof=1).tolist(),gh_mean=gg.mean(0).tolist(),gh_max_abs_line_error=np.max(abs(gg-rb[:,None,:]),axis=0).tolist()))
    data.append(dict(fixture=i,force_norm=nf,rows=rows))
  out=dict(scope="actual original MH kernel; deterministic states and mathematical Gaussian conditional quadrature only; no acquired state distribution or certified physical hold moments",tail_probability=2*ndtr(-L),tail_first_abs_moment=2*phi(L),fixtures=data)
  (HERE/'MH_HOLD_SCORE_FORCE_LINE_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
