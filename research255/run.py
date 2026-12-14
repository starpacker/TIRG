from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research254/run.py').read_text()
exec(s.rsplit('records=[]',1)[0])
out=root/'research255'

def warp(data,z,inverse,mode):
 _,f,S,B=data
 J=np.arange(48)[:,None,None,None]
 r0=mode%10
 if r0==0:unit=np.broadcast_to(f,z.shape)
 elif r0==1:unit=np.exp(-d*J*freq)*f
 elif r0==2:unit=np.exp(-d*J*(freq+82))*f
 else:
  v=np.zeros_like(f)
  v[0,0,0]=114
  unit=np.exp(-d*J*freq)*(v+np.exp(-d*J*82)*(f-v))
 norm=np.sqrt(dot(unit,unit).sum())
 if not norm:return z,0.
 unit=unit/norm
 a=dot(z,unit).sum()
 r=min(.7,g*np.sqrt(d/2)*norm)
 # exact Gaussian two-component tilt or quadratic tilt
 if mode<10:
  scale=1/np.sqrt(1-r*r)
  shift=-r*S*scale**2
  if inverse:
   b=(a-shift)/scale
   jac=np.log(scale)+(b*b-a*a)/2
  else:
   b=a*scale+shift
   jac=np.log(scale)+(a*a-b*b)/2
 else:
  from scipy.special import ndtr,ndtri,expit
  from scipy.optimize import brentq
  p=expit(2*S)
  cdf=lambda x:p*ndtr(x+r)+(1-p)*ndtr(x-r)
  if inverse:
   b=ndtri(cdf(a))
   x=a
  else:
   b=brentq(lambda x:cdf(x)-ndtr(a),a-r-1e-10,a+r+1e-10)
   x=b
  jac=r*r/2+np.logaddexp(S,-S)-np.logaddexp(S-r*x,-S+r*x)
 return z+(b-a)*unit,jac
exec(s[s.rindex('records=[]'):].replace('for mode in (0,1):','for mode in (0,1,2,3,10,11,12,13):').replace('reshape(8,2)','reshape(8,8)'))


