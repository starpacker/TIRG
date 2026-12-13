from gpu import *
def screen(X):
 # absolute field envelopes valid for all signs and clocks
 x=inv(X)
 g=freq*X+fft(x**3/6)
 F=fft((inv(1j*ks*X[:,None])**2).sum(1))
 A=.146;B=.149;delta=.00228
 e=cp.zeros_like(X);e[:,0,0,0]=1
 w0=.02*F-2.28*e
 w1=1.68*e-fft(x*x)/2
 def u(k):
  return abs(inv(k*w0))+A*abs(inv(k*w1))+A*A*abs(inv(k*X))/2+A**3/6
 def norm(a):return cp.sqrt(avg(a*a))
 t2=.0005*avg(u(1)**2)
 r=.001*(abs(inv(g))+u(1))
 R=.001*(abs(inv(freq*g))+u(freq))
 x=abs(x);y=x+r
 Q=abs(inv(freq*X))
 h=.246
 v=cp.sqrt(r*r+h)
 v2=cp.sqrt(r**4+6*r*r*h+3*h*h)
 v3=cp.sqrt(r**6+15*r**4*h+45*r*r*h*h+15*h**3)
 Y=cp.sqrt(y**2+h)
 Y2=cp.sqrt(y**4+6*y*y*h+3*h*h)
 Y3=cp.sqrt(y**6+15*y**4*h+45*y*y*h*h+15*h**3)
 # trapezoidal difference
 trap=avg((2*B*(v3+3*delta*v2+3*delta**2*v+delta**3)+(3*delta*v2+3*delta**2*v+delta**3)*(2*x+v))/24)
 P=B*(1+Y2/2+B*Y/2+B*B/6)
 P0=A*(1+x*x/2+A*x/2+A*A/6)
 change=delta*(1+(x+B)**2/2)+B*((x+B/2)*v+v2/2)
 local=.0005*avg(cp.sqrt(R**2+816.942)*P+Q*change)
 non=.00025*((norm(Y3)/3+norm(P))*norm(P)+(norm(x**3)/3+norm(P0))*norm(P0))
 M=trap+local+non
 prob=cp.minimum(1.,2*cp.exp(cp.minimum(60,15.5*t2))*M**(31/32))
 return cp.stack([trap,local,non,t2,prob],1)
if __name__=='__main__':
 dev=cp.asarray(host.load(root/'research051/dev.npy'))
 for j in range(2):
  t=time.time()
  out=cp.asnumpy(cp.concatenate([screen(x) for x in cp.split(dev,4)]))
  print(time.time()-t,host.quantile(out,[0,.5,1],axis=0))
 host.savetxt(root/'research051/screen.csv',out,delimiter=',')
