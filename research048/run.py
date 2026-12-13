from pathlib import Path
from scipy.special import ndtr
prior=Path(__file__).resolve().parents[1]/'research047'
exec((prior/'run.py').read_text().split('data=[]')[0])
v=np.loadtxt(prior/'fast.csv',delimiter=',')
res=[]
def mass(X,F,s,dummy,lo,hi):
 # interval propagation from a=0
 A=.146
 u=inv(X)
 x=abs(u)+(0 if dummy else A)
 g=freq*X+ft(u**3/6)
 W=-g+s*.02*F
 if dummy:W[0,0,0]-=s*2.28
 dw1=-ft(u*u/2)
 dw1[0,0,0]+=(-1+2.68*dummy)
 dw2=-X/2
 def bound(q):
  return abs(inv(q*W))+A*abs(inv(q*dw1))+A*A*abs(inv(q*dw2))+A**3/6
 r=d*bound(1)
 y=x+r
 q=abs(inv(freq*X))+(0 if dummy else A)+d*bound(freq)
 H=np.sqrt(avg((y**3+.738*y)**2))
 def norm(t):return np.sqrt(avg(t*t))
 h=.246
 def v2(t):return np.sqrt(4*t*t*h+2*h*h)
 def v3(t):return np.sqrt(9*t**4*h+36*t*t*h*h+15*h**3)
 g1=d/4*norm(q*v2(y)+np.sqrt(816.942)*np.sqrt(y**4+18*h*y*y+15*h*h))
 g2=d/24*H*np.max(v2(y))
 g3=norm(x*v2(r)/4+v3(r)/6)
 k=d/2*np.sqrt(816.942)+d/12*norm(v3(y))
 sd=np.sqrt(d)*(g1+g2+g3+82*k)
 m,l=lo[0],np.sqrt(lo[1])
 t=-m/l
 p=ndtr(-t);phi=np.exp(-t*t/2)/np.sqrt(2*np.pi)
 P=max(0,m,m*p+l*phi-sd*np.sqrt(max(0,p*(1-p)-phi**2)),m/2+l/np.sqrt(2*np.pi)-sd*np.sqrt(.25-1/(2*np.pi)))
 B=sd*sd+hi[1]+max(m*m,hi[0]**2)
 return [sd,P,P*P/(P+B)]
for i,j,x in rows:
 X=np.zeros((N,N,7),complex)
 X[I[:,None],I]=x[idx[:,None],idx,:7]
 X*=mask
 F=ft((inv(1j*ks*X)**2).sum(0))
 for s in (-1,1):
  for dummy in (0,1):
   line=v[len(res)]
   assert np.all(line[:4]==[i,j,s,dummy])
   res.append([i,j,s,dummy,*mass(X,F,s,dummy,line[4:6],line[6:8])])
w=np.array(res)
np.savetxt(here/'mass.csv',w,delimiter=',')
print(np.quantile(w[:,4:],[0,.5,1],axis=0))
print(w[w[:,-1].argmin()])
