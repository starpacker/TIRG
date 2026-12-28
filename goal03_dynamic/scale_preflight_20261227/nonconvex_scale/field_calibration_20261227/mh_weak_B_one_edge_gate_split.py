"""Original true MH one-edge B weak derivative: accepted source, drift and gate derivative.
Static mathematical Gaussian cubature diagnostic, and sample-free accepted-source T bound."""
from mh_weak_B_dual_residual import *
from mh_weak_B_charged_stein import gate
from mh_weak_B_short_time_refine import *
from mpmath import iv
from math import nextafter,inf
iv.dps=40
# Signed frozen three-leg combination; damping proxy (before actual finite propagation).
ks=[9,18,45];D=[1-.001*(k+1.7)for k in ks];zeta=[]
for l in range(3):
 la=D[(l+1)%3]*D[(l+2)%3];lb=D[l];zeta.append(sum(la**j*lb**(3-j)for j in range(4))/4)
triidx=np.array(tri) # exact 24 physical rotations from short-time proof
def vecdot(x,y):return np.sum((x.conj()*y).real,axis=1)
def parts(x,y,f,G,grad,alog,alpha,damp=True):
 xx=x[:,triidx];yy=y[:,triidx];ff=f[:,triidx];delta=yy-xx
 c=np.array([float(q)for q in C])*(np.array(zeta)if damp else 1.)
 T=np.zeros(len(x));Cq=T.copy();Wedge=T.copy();Wn=T.copy()
 for l in range(3):
  p=(l+1)%3;q=(l+2)%3
  a=xx[:,:,p]*xx[:,:,q];b=xx[:,:,l];ay=yy[:,:,p]*yy[:,:,q];by=yy[:,:,l]
  T+=c[l]*(a*ff[:,:,l]-b*(ff[:,:,p]*xx[:,:,q]+xx[:,:,p]*ff[:,:,q])).real.mean(1)
  Cq-=c[l]*(b*(ff[:,:,p]*delta[:,:,q]+ff[:,:,q]*delta[:,:,p])).real.mean(1)
  Wedge+=c[l]*(a*by-b*ay).real.mean(1)
 fgrad=vecdot(f,grad)
 return np.stack((T,alpha*T,Cq,alpha*Cq,alpha*(alog<0)*fgrad*Wedge,(1-alpha)*T,(1-alpha)*Cq,fgrad,Wedge),axis=1)
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));sw=0.;sa=np.zeros(9);s2=sa.copy();direct=0.;R=0.;maxg=0
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);y=x-h*G+math.sqrt(2*h)*realvec(zz[:,123:]);H,g,V,_=model(y)
  ell=U-V-np.sum(abs(x-y+h*H)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h);al=np.exp(np.minimum(0.,ell));u=y-x-h*H
  grad=.5*(G-H+Q[None]*u+proj(field(y)**2*field(u))/2)
  w=np.exp(.7*np.sum(abs(x)**2,axis=1)/2-quart/24);p=parts(x,y,f,G,grad,ell,al)
  sa+=w@p;s2+=w@(p*p);sw+=sum(w);R+=w@(1-al)
  tf=.5*vecdot(f,y-x+h*G);tr=.5*vecdot(g,x-y+h*H)
  direct+=w@(.5*al*(tf-tr)*p[:,8]/h)
 a0=sa/sw;return dict(root=root,nodes=len(Z),means=a0.tolist(),std=np.sqrt(np.maximum(0.,s2/sw-a0*a0)).tolist(),decomposed=float(sum(a0[[1,3,4]])),direct=float(direct/sw),mean_rej=float(R/sw))
def rigorous():
 # use existing exact interval output, recompute all exact algebra? This data is already outward verified.
 rr=json.loads((HERE/'MH_WEAK_B_SHORT_TIME_REFINE.json').read_text())['rows']
 # mean and sd provided as ordinary display; recompute exact Gaussian mean/variance rational for bound.
 from mh_weak_B_short_time_refine import wick_mom
 rmax=I('0.0664526566644');ma=1-rmax;rows=[]
 for row in rr:
  target=Fraction(str(row['target']))
  for kind in ('short','finite_damping'):
   m,var=wick_mom(target,finite_damping=(kind=='finite_damping'));cv=I(str(row['CV_upper']));sec=1+cv*cv
   lo=ma*fi(m)-iv.sqrt(fi(var))*iv.sqrt(sec-ma*ma)
   rows.append(dict(target=float(target),kind=kind,accepted_static_T_lower=nextafter(float(lo.a),-inf)))
 return {k:max((z for z in rows if z['kind']==k),key=lambda z:z['accepted_static_T_lower'])for k in ('short','finite_damping')}
if __name__=='__main__':
 out=[];positive=rigorous();print('strict accepted static',positive,flush=True)
 for root in (72501,72502):
  z=run(root,12);out.append(z);print(z,flush=True)
  (HERE/'MH_WEAK_B_ONE_EDGE_GATE_SPLIT.json').write_text(json.dumps(dict(scope='actual static mathematical cubature of J/h terms; only accepted static T bound is rigorous, no camera certificate',rigorous_accepted_T=positive,runs=out),indent=2)+'\n')
