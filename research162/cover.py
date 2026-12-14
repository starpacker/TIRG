import numpy as np
from pathlib import Path
from scipy.special import ndtr,ndtri
here=Path(__file__).resolve().parent
def data():
 return np.vstack([np.load(p) for p in sorted(here.glob('state*.npy'))]).T
def compute(X,h,show=False):
 x2,x4,x6,x8,x,g,qg,q,w0,w1,f,a=X
 # 095 clamp
 x2=np.minimum(4.79,x2+h)
 x4=np.minimum(4.79,x4+1.43*h)
 x=np.minimum(15,x+2.05*h)
 x6=np.minimum((x*x4**2)**(1/3),x6+1.62*h)
 dg=9.06*h+2.05*h*x4*x4/2
 g=np.minimum(125+x6**3/6,g+dg)
 qg=np.minimum(82*g,qg+82*dg)
 w0=np.minimum(13.2,w0+.02*np.sqrt(11)*(2*a+h)*h)
 w1=np.minimum(1.68+x4*x4/2,w1+2.05*h*x2)
 B=.146;d=.00228;p=.246
 u=w0+B*w1+B**2*x2/2+B**3/6
 r=.001*(g+u)
 ri=11.1*r
 Y=x4+3.34*r
 yi=x+ri
 P=B*(1+np.sqrt(Y**4+6*Y**2*p+3*p**2)/2+B*np.sqrt(Y**2+p)/2+B**2/6)
 # G shift and p shift deterministic means
 ch=d*(1+(x4+B)**2/2)+B*((x+B/2)*r+(ri*r+p)/2)
 dg=.001*(qg+82*u)+yi**2*r/2+.123*Y
 # covariance E centered derivative bound
 cv=12.99*B*(Y+B/2)+.246/2*np.sqrt(Y**4+6*Y**2*p+3*p**2)*B*np.sqrt((Y+B/2)**2+p)
 mean=(g+P)*ch+dg*P+cv+.246/2*B**2*((Y+B)**2+p)
 # noise sup L8 below 4; homogeneous Gaussian moment Minkowski
 W=yi+4
 S=Y+1
 P4=B*(1+(S+B)**2/2)
 G2=q+9.06*h+82*r+38+(x6+5*r+1.2)**3/6
 der=(82+W**2/2)*P4+B*(W+B)*(G2+P4)
 v2=np.sqrt((ri*r)**2+6*r*r*p+3*p*p)
 trap=(2*B*((ri+d)*(r+d)**2+3*p*(r+d))+2*x*(3*d*(r*r+p)+3*d*d*r+d**3)+3*d*(ri*r*r+3*r*p)+3*d*d*(r*r+p)+d**3*r+np.sqrt(.002)*(6*B*(v2+2*d*np.sqrt(r*r+p)+d**2)+2*x*(6*d*np.sqrt(r*r+p)+3*d*d)+9*d*v2+6*d*d*np.sqrt(r*r+p)+d**3))/24
 m=trap+.0005*np.sqrt(mean**2+.002*der**2)
 L=2.521
 # all homogeneous constants scale with B or d (clock average)
 z=.481
 M=m*z+.519*(.0005*(g+P)*d*(1+(x4+B)**2/2)+trap)
 t=np.sqrt(.0005)*u
 val=2*L*(ndtr(ndtri(M)+t)+ndtr(ndtri(M*(1-np.exp(-L))/(2*L))+t))
 if show:
  j=val.argmax()
  print('peak',*[round(v[j],5) for v in (x,x4,g,t,ch,dg,P,cv,mean,der,m,M,val)])
 return np.array([M,t,val])
if __name__=='__main__':
 X=data()
 for h in [1.,1.25,1.5,1.75]:print(h,compute(X,h,True).max(1))
