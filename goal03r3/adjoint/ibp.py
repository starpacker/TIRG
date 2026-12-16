"""Single-step adjoint Gaussian integration by parts, diagnostics only."""
from compare import *
from pilot import space,spec
from odd import i,j,k,C,D,z
n=len(T)
Ci=C[:,:n];Di=D[:n]
lap=Ci[k==61].sum(0)
def slope(x,d):
 s=d[:,i]*x[:,j]*x[:,k].conj()+x[:,i]*d[:,j]*x[:,k].conj()+x[:,i]*x[:,j]*d[:,k].conj()
 return s.real@Ci+d[:,61,None].real*Di
def integr(S,A,sgn):
 # sum over signed lambda
 term=np.ones_like(S); prev=0
 out=0
 for r in range(32):
  out=out+term[:,None]*(sgn**(r+1+np.arange(3))/(r+1+np.arange(3)))
  term,prev=(S*term-2*A*prev)/(r+1),term
 return out
def onepair(x,y,xx,fn):
 ux,uy,ell,G,H,F,_=fn(x,y)
 Fy=fn(y,x)[5]
 X=space(x);Y=space(y);d=Y-X
 J=spec((6*X+4*d)*d**2/12-.5*h*space(H)*Y*Y)-h*(K+1)*H
 J[ell>=0]=0
 # Hessian H_F and directional derivative of F
 t=space(Fy)
 HF=(K+1)*Fy+.5*spec(Y*Y*t)
 DF=.02*(spec(Y*space(K*Fy)+t*space(K*y))-K*spec(Y*t))
 A=gaussian(G,x,y)*np.exp(np.minimum(ell,0))
 Sx=scalar(y-x+h*G,F)/2
 Sy=scalar(x-y+h*H,Fy)/2
 Ax=h*norm(F)/4;Ay=h*norm(Fy)/4
 b0=.5*scalar(G+H-J,Fy)
 b1=-.5*(h*scalar(Fy,HF)+scalar(DF,x-y+h*H))
 b2=h*.5*scalar(Fy,DF)
 b3=.5*scalar(F,J)
 bv=np.stack((b0,b1,b2),1)
 X0=xx[:,:n];Y0=score(y)[:,:n]
 F0=slope(y,Fy)
 a1=J-G
 B=(slope(x,a1)+4*slope((x+y)/2,a1)+slope(y,a1))/6+4*lap*(x[:,61,None].real/6+y[:,61,None].real/3)
 # exact passive mean plus half second difference before integration
 odd0=h*B
 even0=h*B*X0+.5*(X0-Y0)**2
 ans=[]
 for r in [1,-1]:
  v1=integr(Sy,Ay,r)
  By=(v1*bv).sum(1)[:,None]
  wx=1+r*X0+.5*(X0**2-z[:n]);wy=1+r*Y0+.5*(Y0**2-z[:n])
  Bx=(b3*integr(Sx,Ax,r)[:,0])[:,None]
  active=h*(By*wy-Bx*wx-v1[:,0,None]*(r+Y0)*F0)
  ans.append(A[:,None]*(active+r*odd0+even0))
 u,v=ans
 dX=xx[:,n:]-X0
 return np.stack(((u-v)/2-dX,(u+v)/2-X0*dX-.5*dX*dX+.5*(z[n:]-z[:n])),1)
def sample(fn,rng,m,copies):
 x=aux(rng,m)/np.sqrt(q)
 ux=fn(x,x)[0]
 w=np.exp(.5*(q[61]-1)*norm(x)-ux)
 xx=score(x)
 out=[]
 for _ in range(copies):
  e=np.sqrt(v)*aux(rng,m)
  out.append((onepair(x,a*x+e,xx,fn)+onepair(x,a*x-e,xx,fn))/2)
 return w,np.stack(out,1)
if __name__=='__main__':
 from time import time
 start=time()
 tmp,fn=force.prepare()
 rng=np.random.default_rng(59123113)
 copies=4
 w,d=[np.concatenate(z) for z in zip(*(sample(fn,rng,64,copies) for _ in range(int(sys.argv[1]))))]
 print('n',len(w),'seconds',time()-start)
 weight=np.gradient(T.astype(float));weight[-1]+=.5;weight[0]+=.5
 weight/=weight.sum()
 W=w/w.mean()
 def qnt(u):return np.quantile(u,[0,.1,.5,.9,.99,.999,1],0)
 print('single',qnt(np.sqrt(W[:,None]*np.sum(d[:,0]**2*weight,-1))))
 print('single mean sq',W@(d[:,0]**2@weight)/len(W))
 obs=W[:,None]*((d.sum(1)**2-(d**2).sum(1))@weight)/(copies*(copies-1))
 print('prod',qnt(obs),'mu se',obs.mean(0),obs.std(0)/np.sqrt(len(W)))
 print('avg',np.mean(W[:,None,None]*d.mean(1),0))
