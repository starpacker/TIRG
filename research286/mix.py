from pathlib import Path
base=Path(__file__).resolve().parents[1]
s=(base/'research178/opt.py').read_text().split('def obj')[0].replace('research136','research214')
exec(s)
def terms(a,b,h):
 k=a-b
 y=8+(x+1)*(k-8)/2
 X=np.arccosh(np.exp(y[:,None]+l))
 prob=np.exp(-(X-2*l)**2/(4*l))+np.exp(-(X+2*l)**2/(4*l))
 front=np.sum((w*(y-k+np.expm1(k-y)))[:,None]*prob/np.tanh(X),axis=0)*(8-k)/2/np.sqrt(4*np.pi*l)+f
 t=np.maximum(0,l[1:]-b)
 back=np.r_[0,np.cumsum(np.diff(l)*np.exp(k)*(np.exp(t/h)-np.exp(-t))*r[:-1])]+u-f
 return (1+h)*front.min()+back.min(),l[front.argmin()],l[back.argmin()]
s=np.arange(1.,12.,.0005)
def C(z,a):
 return np.where(s>a,s-a+np.expm1(a-s),0)*z
def obj(z,delta,show=False):
 a,b,h,z,d,e,k=z
 need=(s*(1-np.exp(-s))-C(z,a)-C(1-z,d))/(1-np.exp(-s/2))**2
 v=need.max()
 A=terms(a,b,h);B=terms(d,e,k)
 val=v*delta+z*A[0]+(1-z)*B[0]
 if show:print(v,s[np.argmax(need)],A,B,val)
 return val
if __name__=='__main__':
 for delta in [.00185,.00055590]:
  z=differential_evolution(obj,[(1.75,2.6),(.29,.37),(.04,.2),(.4,1),(2.5,4),(.29,.415),(.04,.3)],args=(delta,),seed=286,tol=1e-6,popsize=5,maxiter=45)
  print(z.x);obj(z.x,delta,True)
