"""Algebraic audit of conditional label-direction information, true MH path parity.
No physical trajectory acquisition; synthetic test distributions only.
"""
from pathlib import Path
from fractions import Fraction as F
import numpy as np,json,hashlib
from numpy.polynomial.legendre import leggauss
from mpmath import iv
HERE=Path(__file__).resolve().parent
def entropy(p,axis=None):
 return -np.sum(np.where(p>0,p*np.log(np.maximum(p,1e-300)),0.),axis=axis)
def toy(t):
 # D,S equal priors; common leg observation depends only on D.
 # Third latent sign reflection at every D and common leg.
 yy,ww=leggauss(240);y=12*yy;w=12*ww;out=np.zeros(4)
 for k in (0,1):
  pd=np.array([.65,.35]) if k==0 else np.array([.35,.65])
  Z=np.array([[.4,1.3],[.2,.8]])+.15*k
  W=np.array([[.3,.7],[.6,.4]])
  mu=np.stack([Z,-Z],1);prior=pd[:,None,None]*.25*W[:,None,:]
  a=prior[:,:,:,None]*np.exp(-.5*(y[None,None,None,:]-np.sqrt(t)*mu[:,:,:,None])**2)/np.sqrt(2*np.pi)
  p=a.sum(2);tot=p.sum((0,1));post=p/tot[None,None,:]
  m=(a*mu[:,:,:,None]).sum(2)/np.maximum(p,1e-300);md=(post*m).sum(1)/np.maximum(post.sum(1),1e-300);ms=(post*m).sum(0)/np.maximum(post.sum(0),1e-300);m0=(post*m).sum((0,1))
  ident=m-md[:,None,:]-ms[None,:,:]+m0[None,None,:]
  v1=(post*(m-ms[None,:,:])**2).sum((0,1));v2=(post*(md[:,None,:]-m0)**2).sum((0,1))
  pure=(post*ident**2).sum((0,1));cross=(post*(md[:,None,:]-m0)*(ms[None,:,:]-m0)).sum((0,1))
  assert np.max(abs((v1-v2)-(pure-2*cross)))<1e-12
  mi=entropy(post.sum(0),0)+entropy(post.sum(1),0)-entropy(post,(0,1))
  out+=np.array([np.dot(w,tot*mi),np.dot(w,tot*(v1-v2)),np.dot(w,tot*pure),np.dot(w,tot*cross)])
 return out
def check_information():
 x,w=leggauss(64);rows=np.array([toy((z+1)/2)for z in x]);integral=(w[:,None]*rows).sum(0)/2
 actual=toy(1)[0]-toy(0)[0]
 err=abs(actual-integral[1]/2);assert err<1e-9
 print('conditional JS gain',actual,'integrated response',integral[1]/2,'pure',integral[2]/2,'cross',-integral[3],'error',err)
 # exact posterior Bernoulli label KL <= 2 chi², and curvature increment bound
 rng=np.random.default_rng(20261227);mx=0.;m2=0.
 def phi(r):return ((1+r)*np.log(1+r)+(1-r)*np.log(1-r))/2
 def K(r):return 2*r*np.arctanh(r)
 for _ in range(2000):
  p=rng.random((2,2));p/=p.sum();u=p[0].sum()-p[1].sum();a=(p[0,0]-p[0,1])/p[0].sum();b=(p[1,0]-p[1,1])/p[1].sum()
  chi=.25*np.log(p[0,0]*p[1,1]/(p[0,1]*p[1,0]))
  da=phi(a)-phi(b)-np.arctanh(b)*(a-b);db=phi(b)-phi(a)-np.arctanh(a)*(b-a)
  v=p[0].sum()*da+p[1].sum()*db;mx=max(mx,v-2*chi*chi)
  rs=(p[0]-p[1])/p.sum(0);mi=(p.sum(0)*phi(rs)).sum()-phi(u);c=1.37;t=np.tanh(c/2)
  def cap(x):return K(x)if abs(x)<=t else (c+np.sinh(c))*abs(x)+1-np.cosh(c)
  m2=max(m2,np.dot(p.sum(0),[cap(x)for x in rs])-cap(u)-4*np.cosh(c/2)**2*mi)
 assert mx<1e-12 and m2<1e-12
 print('2000 local posterior tables max violations',mx,m2)
def check_path():
 h=.001;g=.02
 def Vgrad(x):return x+x**3/6
 def force(x):return g*(.3+x*x)
 def term(x,y):
  f=force(x);theta=np.sqrt(h/2)*f;xi=(y-x+h*Vgrad(x))/np.sqrt(2*h);return theta*xi,theta*theta
 x=[.3];records=[]
 for y,acc in [(.28,True),(.7,False),(.32,True),(.42,True),(-.1,False),(.38,True)]:
  z=x[-1];records.append((z,y,acc));x.append(y if acc else z)
 def w(s,x):return np.exp(s*.3*x-.15*x*x+.01*s*x**3)
 ell=np.zeros((2,2))
 for d in (0,1):
  rec=records if d==0 else [(y,z,True)if a else(z,y,False)for z,y,a in records[::-1]]
  for j,s in enumerate((1,-1)):
   ell[d,j]=np.log(w(s,x[0]if d==0 else x[-1]))+sum(s*term(z,y)[0]-.5*term(z,y)[1]for z,y,a in rec)
 b=(ell[0,0]+ell[0,1]-ell[1,0]-ell[1,1])/4
 e=(ell[0,0]-ell[0,1]-ell[1,0]+ell[1,1])/4
 B=.25*np.log(w(1,x[0])*w(-1,x[0])/(w(1,x[-1])*w(-1,x[-1])))-.25*(h/2)*(force(x[0])**2-force(x[-1])**2)
 E=.25*np.log(w(1,x[0])/w(-1,x[0])*w(-1,x[-1])/w(1,x[-1]))+.25*sum((force(z)+force(y))*(y-z)for z,y,a in records if a)+.25*h*(force(x[0])*Vgrad(x[0])-force(x[-1])*Vgrad(x[-1]))
 assert max(abs(B-b),abs(E-e))<1e-13
 print('rejected-step cancellation and clock telescoping',abs(B-b),abs(E-e))
def tail_table(path):
 iv.dps=48
 R=iv.mpf
 def rat(x):return R(x.numerator)/R(x.denominator)
 def up(x):
  z=F(int((x*10**16).b)+1,10**16);assert rat(z)>x;return z
 d=json.loads(path.read_text());strike={int(k):F(v['call'])for k,v in d.items()}
 # Tail table from prior frozen conditional certificate; same outside tail.
 rows=[]
 # B mix bound follows same pointwise inequality as A when geometry g* smaller.
 mix=F('2.935')*(F('.000616031760613')+F('.000006159986725'))+F('.00007526458')
 old=F('.005035904106687')
 for c in [205,250,300,350,400,450,520]:
  strikes=sorted(k for k in strike if k>=c)
  if not strikes or strikes[0]!=c:continue
  cost=R(0)
  for i,j in zip(strikes,strikes[1:]):
   x,y=iv.exp(R(i)/100),iv.exp(R(j)/100);delta=R(j-i)/100;slope=rat(strike[j]-strike[i])/(y-x)
   cost+=(rat(strike[i])-x*slope)*(delta+1/x-1/y)+slope*(delta+y-x)
  cost+=rat(strike[4000])*(82+iv.exp(R(-40)))+R('1.8e-16');T=up(cost)
  C=up(2+iv.exp(R(c)/100)+iv.exp(-R(c)/100))
  threshold=(old-mix-T)/C
  rows.append(dict(c=c/100,tail_upper=float(T),curvature_upper=float(C),conditional_JS_threshold_to_improve=float(threshold)))
 print('B mix upper',float(mix),'conditional gain threshold table',rows)
 out={'scope':'old protected MH tail table, alternative upper conditional on new JS gain certificate, not actual endpoint improvement','source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'B_mixed_KL_upper':float(mix),'old_B_fixed_upper':float(old),'rows':rows}
 (HERE/'MH_THIRD_INTERACTION_THRESHOLD.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
 check_information();check_path()
 path=HERE.parents[2]/'tirg_collab_phase03_20261227/audit/TIRG_Phase03_replay/mh/inputs/tails.json'
 tail_table(path)
