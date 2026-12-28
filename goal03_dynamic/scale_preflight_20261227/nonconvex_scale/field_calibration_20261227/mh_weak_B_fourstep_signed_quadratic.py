"""Exact signed quadratic residual identity evaluated by independent mathematical proposal coordinates.
No physics acquisitions; sample averages are not population certificates."""
from mh_weak_B_four_step_charged import *
import json
N=123
rr=np.array([r[1] for r in rots])
r0=np.array([ix[k]for k in Cams]);r=rr[:,r0]
p=122-r[:,[1,2,0]];q=122-r[:,[2,0,1]]
D=1-h*(K+1.7);da=D[p]*D[q];db=D[r]
def u(x):
 return x[:,p]*x[:,q],x[:,r]
def wedge(A,B):
 return np.conj(A[0])*B[1]-np.conj(B[0])*A[1]
def edge(z,eta):
 G,f,U,quart=model(z);m=z-h*G;y=m+eta
 Gy,fy,Uy,_=model(y)
 ell=U-Uy-np.sum(abs(z-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-z+h*G)**2,axis=1)/(4*h)
 al=np.exp(np.minimum(0.,ell))
 tf=.5*np.sum((f.conj()*(y-z+h*G)).real,axis=1);tr=.5*np.sum((fy.conj()*(z-y+h*Gy)).real,axis=1)
 v0=y-z-h*Gy
 grad=.5*(G-Gy+Q[None]*v0+proj(field(y)**2*field(v0))/2)
 return m,y,al,tf-tr,ell,grad,quart
def single(x,eta,kind):
 m,y,al,_,ell,g,_=edge(x,eta);a0,b0=u(x);ma,mb=u(m);ya,yb=u(y)
 if kind=='raw':return ma-da*a0+(1-al[:,None,None])*(a0-ya),mb-db*b0+(1-al[:,None,None])*(b0-yb)
 # exact OU-inverse derivative for a quadratic and b linear, with raw physical coordinates
 w=al[:,None,None]*(ell<0)[:,None,None]*2*h
 return (ma-da*a0+(1-al[:,None,None])*(a0-ma)+w*((m[:,q]+eta[:,q]/2)*g[:,p]+(m[:,p]+eta[:,p]/2)*g[:,q]),
 mb-db*b0+(1-al[:,None,None])*(b0-mb)+w*g[:,r])
def anti(x,eta,kind):
 a=single(x,eta,kind);b=single(x,-eta,kind);return tuple((u+v)/2 for u,v in zip(a,b))
def prop(x,z,eta):
 _,y,al,*_=edge(x,z);e=anti(x,eta,'stein');ey=anti(y,eta,'stein')
 return tuple((1-al[:,None,None])*a+al[:,None,None]*b for a,b in zip(e,ey))
def run(root,lg):
 # x~historical v=K+1.7; independent coordinates for primary edge, left e, right e,
 # left K e (z plus independent e proposal), right K e (z plus independent e proposal).
 Z=ndtri(qmc.Sobol(8*N,scramble=True,seed=root).random_base2(lg));sw=0.;sums=np.zeros((2,3));sq=np.zeros((2,3));ab=np.zeros((2,3));orbit0=np.zeros((2,3))
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:N])*np.sqrt(v)[None];eta=[np.sqrt(2*h)*realvec(zz[:,j*N:(j+1)*N])for j in range(1,8)]
  _,y,al,score,_,_,quart=edge(x,eta[0]);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  ex=anti(x,eta[1],'stein');ey=anti(y,eta[2],'stein')
  kx=prop(x,eta[3],eta[4]);ky=prop(y,eta[5],eta[6])
  X=np.stack(((da+db)*wedge(ex,ey),
    np.conj(kx[0])*ey[1]-np.conj(ky[0])*ex[1],
    np.conj(ex[0])*ky[1]-np.conj(ey[0])*kx[1]),axis=1).real
  X*=cw[None,None,None,:]*al[:,None,None,None]*score[:,None,None,None]/2
  # orbit then leg sum, signed terms. Compare unprojected original fixed orientation.
  for k,Y in enumerate((X.mean(axis=2).sum(axis=-1),X[:,:,0,:].sum(axis=-1))):
   sums[k]+=np.sum(w[:,None]*Y,axis=0);sq[k]+=np.sum(w[:,None]*Y**2,axis=0);ab[k]+=np.sum(w[:,None]*abs(Y),axis=0)
   orbit0[k]+=np.sum(w[:,None]*Y.sum(axis=1)[:,None]**2,axis=0)
 return dict(root=root,nodes=len(Z),full_orbit_or_single_orientation_mean=(sums/sw).tolist(),full_orbit_or_single_abs=(ab/sw).tolist(),full_orbit_or_single_RMS=np.sqrt(sq/sw).tolist(),sum_RMS=np.sqrt(orbit0[:,0]/sw).tolist(),total_means=(sums.sum(axis=-1)/sw).tolist(),orbits=len(rr))
if __name__=='__main__':
 rows=[]
 for root in (8751,8752):
  out=run(root,10);rows.append(out);print(out,flush=True)
  (HERE/'MH_WEAK_B_FOURSTEP_SIGNED_QUADRATIC.json').write_text(json.dumps(dict(scope='static independently proposed nested mathematical kernels; no population certificate; signed full 48 group (24 distinct planar camera orientations) projected before taking moments',runs=rows),indent=2)+'\n')
