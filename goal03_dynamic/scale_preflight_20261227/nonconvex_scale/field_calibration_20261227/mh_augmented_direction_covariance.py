"""Original discrete-MH direction-only latent score identities.
Actual original Fourier kernel deterministic algebra fixtures plus finite enumerated toy; no physical acquisition."""
import itertools,math,json
import numpy as np
from pathlib import Path
HERE=Path(__file__).parent
W=np.array([k for k in itertools.product(range(-3,4),repeat=3)if np.dot(k,k)<=9])
K=9*(W*W).sum(1);Q=1+K;ix={tuple(k):i for i,k in enumerate(W)};h=.001;n=13;N=n**3;cells=tuple(W[:,i]%n for i in range(3));assert len(W)==123
def field(x):
 z=np.zeros((n,n,n),complex);z[cells]=x;return (np.fft.ifftn(z)*N).real
def proj(x):return (np.fft.fftn(x)/N)[cells]
def model(x):
 y=field(x);G=Q*x+proj(y**3)/6;f=.02*proj(sum(field(3j*W[:,i]*x)**2 for i in range(3)));U=.5*np.sum(Q*abs(x)**2)+np.mean(y**4)/24;return G,f,U
def state(scale,phase):
 a=np.zeros(123,complex);a[ix[(0,0,0)]]=scale*.05
 for j,k in enumerate(W):
  if j<=61:continue
  amp=scale*(.02+.002*(j%5))/np.sqrt(Q[j]);a[j]=amp*np.exp(1j*(phase+.47*j));a[ix[tuple(-k)]]=a[j].conj()
 return a
def dot(x,y):return float(np.vdot(x,y).real)
def edge(x,y):
 G,f,U=model(x);s=h/2*dot(f,f);t=.5*dot(f,y-x+h*G)
 return t,s,G,f,U
def logq(m,y):return -np.sum(abs(y-m)**2)/(4*h)
def loggate(x,y):
 G,f,U=model(x);H,_,V=model(y);return U-V+logq(y-h*H,x)-logq(x-h*G,y)
def actual_fixture():
 out=[]
 for scale in (1.,3.,6.):
  path=[state(scale*(1+.02*np.sin(i)),.15+.011*i)for i in range(17)]
  # manually specified hold flags, candidate values, no draws from physical simulator.
  events=[]
  for i in range(16):
   x=path[i]
   if i in (1,5,9,12):
    y=path[i+1];path[i+1]=x.copy();events.append((x,y,False))
   else:events.append((x,path[i+1],True))
  Sf=Sr=Tf=Tr=0.;line=0.;maxerr=0.;maxdet=0.;gateerr=0.;gatediff=[]
  for x,y,acc in events:
   tf,sf,G,f,U=edge(x,y)
   if acc:
    tr,sr,J,g,V=edge(y,x);line+=.5*dot(f+g,y-x)
    # true passive accepted gate detailed balance in relative Gibbs measure.
    lhs=-U+logq(x-h*G,y)+min(0.,loggate(x,y));rhs=-V+logq(y-h*J,x)+min(0.,loggate(y,x));gateerr=max(gateerr,abs(lhs-rhs))
   else:tr,sr,J,g,V=tf,sf,G,f,U
   Sf+=tf;Sr+=tr;Tf+=sf;Tr+=sr
   for sig in (1.,-1.):
    qratio=logq(x-h*G+h*sig*f,y)-logq(x-h*G,y)
    maxerr=max(maxerr,abs(qratio-(sig*tf-sf/2)))
    # actual accepted/rejected common gate factor cancels from RN candidate likelihood.
   if acc:
    e1=tf-tr-(.5*dot(f+g,y-x)+h/2*(dot(f,G)-dot(g,J)));maxdet=max(maxdet,abs(e1))
  G0,f0,_=model(path[0]);Gm,fm,_=model(path[-1]);tel=h/2*(dot(f0,f0)-dot(fm,fm));telS=line+h/2*(dot(f0,G0)-dot(fm,Gm))
  assert abs(Tf-Tr-tel)<1e-12 and abs(Sf-Sr-telS)<1e-12
  e=-(Tf+Tr)/4;d=(Tr-Tf)/4;u=(Sf+Sr)/2;v=(Sf-Sr)/2
  Lf=np.exp(-Tf/2)*np.cosh(Sf);Lr=np.exp(-Tr/2)*np.cosh(Sr)
  diff=2*np.exp(e)*(np.sinh(d)*np.cosh(u)*np.cosh(v)+np.cosh(d)*np.sinh(u)*np.sinh(v))
  assert abs(diff-(Lf-Lr))<1e-12
  out.append(dict(scale=scale,accepted=12,holds=4,proposal_identity_err=maxerr,accepted_DB_error=gateerr,edge_sumdiff_error=maxdet,TF_minus_TR=Tf-Tr,tel_T=tel,SF_minus_SR=Sf-Sr,tel_S=telS,weight_diff=Lf-Lr,covariance_piece=2*np.exp(e)*np.cosh(d)*np.sinh(u)*np.sinh(v),even_piece=2*np.exp(e)*np.sinh(d)*np.cosh(u)*np.cosh(v)))
 return out

# Finite exact passive reversible enumerated model: proposal ±1 on 5-state ring.
XS=np.arange(-2,3);pot=.31*XS**2;gibbs=np.exp(-pot);gibbs/=gibbs.sum()
def cand(i,d):return (i+d)%5
def amp(i):return .16+.03*XS[i]**2
def events(i):
 for d in (-1,1):
  j=cand(i,d);a=min(1.,np.exp(pot[i]-pot[j]));t=d*amp(i);s=2*np.log(np.cosh(amp(i)))
  for f,p in ((True,a/2),(False,(1-a)/2)):
   if p>0:yield (j if f else i,d,f,p,t,s)
def revscore(i,j,d,f):
 if f:return -d*amp(j),2*np.log(np.cosh(amp(j)))
 return d*amp(i),2*np.log(np.cosh(amp(i)))
def toy(pre=2,mid=2):
 L=2*pre+mid;stop=pre+mid
 # passive exact prepared density even/odd and weak score moments from Gibbs (first and second derivative).
 wa=np.copy(gibbs);wb=wa.copy();H=np.zeros(5);G=np.zeros(5)
 for k in range(pre):
  aa=np.zeros(5);bb=aa.copy();hh=aa.copy();gg=aa.copy()
  for i in range(5):
   for j,d,f,p,t,s in events(i):
    aa[j]+=wa[i]*p*np.exp(t-s/2);bb[j]+=wb[i]*p*np.exp(-t-s/2)
    hh[j]+=(H[i]+gibbs[i]*t)*p
    # s in finite model is exact finite tilt normalization; weak quadratic compensator t² because t=±amp.
    gg[j]+=(G[i]+2*H[i]*t+gibbs[i]*(t*t-amp(i)**2))*p
  wa,wb,H,G=aa,bb,hh,gg
 wa/=gibbs;wb/=gibbs;H/=gibbs;G/=gibbs
 assert np.max(abs(wa-wb[::-1]))<1e-13
 accum={};counts=0;cent={}
 def rec(x,ev,p):
  nonlocal counts
  if len(ev)<L:
   i=x[-1]
   for j,d,f,pr,t,s in events(i):rec(x+[j],ev+[(i,j,d,f,t,s)],p*pr)
   return
  counts+=1;movie=tuple(int(abs(XS[x[i]]))for i in range(pre,stop+1));sf=tf=sr=tr=0.;sfw=tfw=srw=trw=0.
  for i,(j,k,d,f,t,s) in enumerate(ev):
   tr0,sr0=revscore(j,k,d,f)
   if i<stop:sf+=t;tf+=s;sfw+=amp(j)**2
   if i>=pre:sr+=tr0;tr+=sr0;srw+=amp(k if f else j)**2
  F=np.exp(-tf/2)*np.cosh(sf);R=np.exp(-tr/2)*np.cosh(sr);dd=(tr-tf)/4;ee=-(tr+tf)/4;u=(sf+sr)/2;v=(sf-sr)/2
  a=2*np.exp(ee)*np.sinh(dd)*np.cosh(u)*np.cosh(v);b=2*np.exp(ee)*np.cosh(dd)*np.sinh(u)*np.sinh(v)
  assert abs(a+b-F+R)<1e-12
  vals=np.array([1.,F,R,tf,tr,a,b,np.sinh(u),np.sinh(v),.5*(sf**2-sr**2-sfw+srw),sf,sr])
  accum[movie]=accum.get(movie,np.zeros(len(vals)))+p*vals
  key=tuple(ev[pre:stop]);vals2=np.r_[1,F,R,.5*(sf**2-sr**2-sfw+srw)]
  cent[key]=cent.get(key,np.zeros(4))+p*vals2
 for i in range(5):rec([i],[],gibbs[i])
 # Compare exact endpoint prepared density formula to full augmented path integration.
 errs=[]
 for key,vv in cent.items():
  x=key[0][0];y=key[-1][1];sf=tf=sr=tr=sfw=srw=0.
  for j,k,d,f,t,s in key:
   tr0,sr0=revscore(j,k,d,f);sf+=t;tf+=s;sr+=tr0;tr+=sr0;sfw+=amp(j)**2;srw+=amp(k if f else j)**2
  pp=np.exp(-tf/2)*(wa[x]*np.exp(sf)+wb[x]*np.exp(-sf))/2;qq=np.exp(-tr/2)*(wa[y]*np.exp(sr)+wb[y]*np.exp(-sr))/2
  weak=.5*(G[x]-G[y]+2*H[x]*sf-2*H[y]*sr+sf**2-sr**2-sfw+srw)
  errs.append(max(abs(pp-vv[1]/vv[0]),abs(qq-vv[2]/vv[0]),abs(weak-vv[3]/vv[0])))
 rel=[];I=0.;upper=0.;price=0.
 for movie,vv in accum.items():
  z,F,R,TF,TR,a,b,mu,mv,weak,sf,sr=vv/vv[0]
  # sign inversion is invisible to |x|; odd factors conditional mean vanish.
  assert abs(mu)<1e-12 and abs(mv)<1e-12 and abs(sf)<1e-12 and abs(sr)<1e-12
  assert R>=np.exp(-TR/2)-1e-12
  assert abs(F-R-a-b)<1e-12
  I+=vv[0]*F*np.log(F/R);upper+=vv[0]*(a+b)**2*np.exp(TR/2);price+=vv[0]*(F-R)**2/R
  rel.append(dict(movie=movie,passive_prob=vv[0],F=F,R=R,conditional_even=a,conditional_covariance=b,weak_signed=weak,den_floor=np.exp(-TR/2)))
 assert max(errs)<1e-11 and I<=price+1e-12<=upper+1e-12
 return dict(paths=counts,central_density_and_weak_score_identity_error=max(errs),KL=I,true_chi_upper=price,Jensen_floor_chi_upper=upper,movies=rel)
if __name__=='__main__':
 a=actual_fixture();b=toy();out=dict(scope='deterministic actual original Fourier algebra and exact enumerated finite toy only; no physical movie acquisition or population estimate',actual=a,toy=b);(HERE/'MH_AUGMENTED_DIRECTION_COVARIANCE_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(a);print({k:v for k,v in b.items()if k!='movies'})
